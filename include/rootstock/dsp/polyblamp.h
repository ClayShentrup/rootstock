// Rootstock: polyBLAMP (and polyBLEP) corrections for corners and steps between samples.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// A hard clamp, or a clamp that switches a network into another topology, puts a corner (a jump in slope) into the
// signal at some instant between two samples. Sampling that corner aliases. The band-limited ramp (BLAMP) method
// (Esqueda, Valimaki & Bilbao, "Rounding corners with BLAMP", DAFx-16; Esqueda, Bilbao & Valimaki, "Aliasing reduction in
// clipped signals", IEEE TSP 64(20), 2016) adds, around the corner, the difference between a band-limited ramp and the
// trivial one, scaled by the slope change. The polynomial versions use B-spline kernels:
//   2-point: the linear B-spline (triangle, support +/-1)     -> residual (1 - |u|)^3 / 6
//   4-point: the cubic B-spline (support +/-2)                -> residual from the 5th-power truncated sum below
// with u = (sample time - corner time) in samples. The residuals are evaluated directly from the B-splines' truncated
// power form, so they are exact, not fitted. See docs/techniques/polyblamp.md.
//
//   CornerCorrector<P>  corrects any signal at corners/steps the caller reports (with the slope change, or measured
//                       from the signal itself). This is the version for a clamp that switches a network: report the
//                       crossing time on the downstream signal, and its slope change (instantaneous gain x the clamp
//                       node's slope change), or let the corrector measure it.
//   BlampClipper<P>     a hard clipper with the corrections built in (crossings by linear interpolation).
//
// Both delay the signal by kLatency samples (P/2 + 1). Inside a feedback loop, correct an output tap, not the loop path.
#pragma once
#include <algorithm>
#include <cmath>

namespace rootstock::dsp {

namespace blamp {
// truncated powers: (x)_+^p
inline double tp(double x, int p) {
    if (x <= 0) return 0;
    double r = x;
    for (int i = 1; i < p; ++i) r *= x;
    return r;
}
// band-limited ramp and step (unit slope change / unit jump at u = 0), for P = 2 or 4
template <int P> inline double ramp(double u);
template <int P> inline double step(double u);
template <> inline double ramp<2>(double u) { return (tp(u + 1, 3) - 2 * tp(u, 3) + tp(u - 1, 3)) / 6; }
template <> inline double step<2>(double u) { return (tp(u + 1, 2) - 2 * tp(u, 2) + tp(u - 1, 2)) / 2; }
template <> inline double ramp<4>(double u) {
    return (tp(u + 2, 5) - 4 * tp(u + 1, 5) + 6 * tp(u, 5) - 4 * tp(u - 1, 5) + tp(u - 2, 5)) / 120;
}
template <> inline double step<4>(double u) {
    return (tp(u + 2, 4) - 4 * tp(u + 1, 4) + 6 * tp(u, 4) - 4 * tp(u - 1, 4) + tp(u - 2, 4)) / 24;
}
// residuals: band-limited minus trivial (zero for |u| >= P/2)
template <int P> inline double rampResidual(double u) { return std::abs(u) >= P / 2 ? 0.0 : ramp<P>(u) - (u > 0 ? u : 0.0); }
template <int P> inline double stepResidual(double u) { return std::abs(u) >= P / 2 ? 0.0 : step<P>(u) - (u > 0 ? 1.0 : 0.0); }

// the fraction d in [0, 1] where the segment a -> b crosses t (call only when it does)
inline double crossing(double a, double b, double t) {
    const double den = b - a;
    return den != 0 ? std::clamp((t - a) / den, 0.0, 1.0) : 0.0;
}
}  // namespace blamp

template <int P>
class CornerCorrector {
    static_assert(P == 2 || P == 4, "polyBLAMP with 2 or 4 points");
    static constexpr int H = P / 2;
    static constexpr int RING = 8, M = RING - 1;

public:
    static constexpr int kLatency = H + 1;

    void reset() {
        for (int i = 0; i < RING; ++i) val[i] = raw[i] = 0;
        n = 0; npend = 0;
    }
    // Report a corner between the last pushed sample and the next one, at fraction d in [0, 1) after the last one,
    // with the given change of slope (per sample, after minus before). Call before process() of the next sample.
    inline void addCorner(double d, double dSlope) { apply(d, dSlope, false); }
    // The same, for a jump of the given height (polyBLEP).
    inline void addStep(double d, double height) { apply(d, height, true); }
    // A corner whose slope change is measured from the signal itself: the slope after (from the two samples after the
    // corner) minus the slope before (from the two samples before it); resolved one sample later, inside the latency.
    // Valid where the corrected signal follows the switch instantly (a resistive network, a gain that changes with the
    // topology). Where the network after the switch has memory, its own response smears the kink over several samples
    // and the measured change over-corrects: use addCorner with the slope change times the instantaneous gain.
    inline void addCornerAuto(double d) {
        if (npend < kMaxPending) pend[npend++] = {d, n + 1, false};
    }
    // A corner known to lie between the last pushed sample and the next, whose time AND slope change are both measured
    // from the signal: the corner is where the line through the two samples before it meets the line through the two
    // after it. For a switch whose instant is not tracked (a solver that only reports which regime it is in), and for
    // corners much sharper than a sample (a slewing output reaching a rail, a pair switching over).
    inline void addCornerFit() {
        if (npend < kMaxPending) pend[npend++] = {0.5, n + 1, true};
    }
    // Push one sample, get the corrected sample from kLatency samples ago.
    inline double process(double y) {
        val[n & M] += y;
        raw[n & M] = y;
        for (int i = 0; i < npend;) {
            if (pend[i].resolveAt == n) {
                const long c = n - 1;   // the corner lies between c - 1 and c
                const double before = raw[(c - 1) & M] - raw[(c - 2) & M], after = raw[n & M] - raw[c & M];
                double d = pend[i].d;
                if (pend[i].fit) {   // the two lines meet at c - 1 + d
                    const double den = before - after;
                    d = std::abs(den) > 1e-300 ? std::clamp((raw[c & M] - raw[(c - 1) & M] - after) / den, 0.0, 1.0) : 0.5;
                }
                spread((double)(c - 1) + d, after - before, false);
                pend[i] = pend[--npend];
            } else ++i;
        }
        const long o = n - kLatency;
        const double out = val[o & M];
        val[o & M] = 0;
        ++n;
        return out;
    }

private:
    inline void apply(double d, double amount, bool isStep) { spread((double)(n - 1) + d, amount, isStep); }
    // add amount * residual(i - t) to every sample i the kernel reaches
    inline void spread(double t, double amount, bool isStep) {
        const long first = (long)std::floor(t) - H + 1;
        for (long i = first; i < first + P; ++i) {
            const double u = (double)i - t;
            val[i & M] += amount * (isStep ? blamp::stepResidual<P>(u) : blamp::rampResidual<P>(u));
        }
    }
    struct Pending { double d; long resolveAt; bool fit; };
    static constexpr int kMaxPending = 4;
    double val[RING] = {}, raw[RING] = {};
    Pending pend[kMaxPending] = {};
    int npend = 0;
    long n = 0;
};

// Hard clipper to [lo, hi] with polyBLAMP corrections at every threshold crossing (linear-interpolated crossing time and
// slope). Output delayed by kLatency samples.
template <int P>
class BlampClipper {
public:
    static constexpr int kLatency = CornerCorrector<P>::kLatency;
    void set(double lo, double hi) { l = lo; u = hi; }
    void reset(double x0 = 0) { cc.reset(); xp = x0; }
    inline double process(double x) {
        const double a = xp, b = x, mu = b - a;
        if ((a > u) != (b > u)) cc.addCorner(blamp::crossing(a, b, u), b > u ? -mu : mu);
        if ((a < l) != (b < l)) cc.addCorner(blamp::crossing(a, b, l), b < l ? -mu : mu);
        xp = x;
        return cc.process(b < l ? l : (b > u ? u : b));
    }

private:
    CornerCorrector<P> cc;
    double l = -1, u = 1, xp = 0;
};

}  // namespace rootstock::dsp
