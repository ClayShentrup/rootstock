// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/polyblamp.h>

#include "check.h"

using namespace rootstock::dsp;

static void residuals() {
    // 2-point: (1 - |u|)^3 / 6, Esqueda, Valimaki & Bilbao's polyBLAMP
    double w = 0;
    for (double u = -1; u <= 1; u += 0.001) w = std::max(w, std::abs(blamp::rampResidual<2>(u) - std::pow(1 - std::abs(u), 3) / 6));
    CHECK(w < 1e-14, "2-point residual: %.3g", w);
    // the band-limited ramp and step: 0 before the support, the trivial ramp/step after it, continuous everywhere
    for (double u : {-3.0, -2.0, 2.0, 3.0, 7.5}) {
        CHECK_NEAR(blamp::ramp<4>(u), u > 0 ? u : 0, 1e-12, "4-point ramp outside the support");
        CHECK_NEAR(blamp::step<4>(u), u > 0 ? 1 : 0, 1e-12, "4-point step outside the support");
    }
    for (double u : {-1.0, 0.0, 1.0}) {
        CHECK_NEAR(blamp::ramp<4>(u - 1e-9), blamp::ramp<4>(u + 1e-9), 1e-8, "4-point ramp continuity at a knot");
        CHECK_NEAR(blamp::step<4>(u - 1e-9), blamp::step<4>(u + 1e-9), 1e-8, "4-point step continuity at a knot");
    }
    CHECK_NEAR(blamp::step<2>(0), 0.5, 1e-15, "2-point step at the jump");
    CHECK_NEAR(blamp::step<4>(0), 0.5, 1e-15, "4-point step at the jump");
}

static void latency() {
    CornerCorrector<4> c;
    c.reset();
    double w = 0;
    std::vector<double> x(200);
    for (size_t i = 0; i < x.size(); ++i) x[i] = std::sin(0.1 * (double)i);
    for (size_t i = 0; i < x.size(); ++i) {
        const double y = c.process(x[i]);
        if (i >= (size_t)CornerCorrector<4>::kLatency) w = std::max(w, std::abs(y - x[i - CornerCorrector<4>::kLatency]));
    }
    CHECK(w == 0, "no corners: a pure delay of kLatency (%.3g)", w);
}

template <int P>
static std::vector<double> clip(double amp, size_t f0, size_t N, int mode) {
    BlampClipper<P> b; b.set(-1, 1);
    const double w = 2 * kPi * (double)f0 / (double)N;
    const int L = BlampClipper<P>::kLatency;
    std::vector<double> y(N);
    const size_t warm = 64;
    b.reset(amp * std::sin(w * -1.0));
    for (size_t n = 0; n < N + warm + (size_t)L; ++n) {
        const double x = amp * std::sin(w * ((double)n - (double)warm));
        const double v = mode == 0 ? std::clamp(x, -1.0, 1.0) : b.process(x);
        const long k = (long)n - (long)warm - (mode == 0 ? 0 : L);
        if (k >= 0 && k < (long)N) y[(size_t)k] = v;
    }
    return y;
}

static void clipper() {
    const size_t N = 1 << 16, f0 = 2311;
    for (double amp : {1.5, 4.0}) {
        const auto t = clip<2>(amp, f0, N, 0), b2 = clip<2>(amp, f0, N, 1), b4 = clip<4>(amp, f0, N, 1);
        const double triv = aliasingDb(t, f0), a2 = aliasingDb(b2, f0), a4 = aliasingDb(b4, f0);
        const double trivLo = aliasingDb(t, f0, f0), a2Lo = aliasingDb(b2, f0, f0), a4Lo = aliasingDb(b4, f0, f0);
        std::printf("  hard clip x%.1f: trivial %.1f dB (below f0 %.1f), polyBLAMP-2 %.1f (%.1f), polyBLAMP-4 %.1f (%.1f)\n",
                    amp, triv, trivLo, a2, a2Lo, a4, a4Lo);
        CHECK(a2 < triv - 8, "polyBLAMP-2 x%.1f: %.1f vs %.1f dB", amp, a2, triv);
        CHECK(a4 < a2, "polyBLAMP-4 x%.1f beats 2-point: %.1f vs %.1f dB", amp, a4, a2);
        CHECK(a2Lo < trivLo - 10, "polyBLAMP-2 x%.1f below f0: %.1f vs %.1f dB", amp, a2Lo, trivLo);
    }
    // a signal that crosses both rails within one sample (a near-Nyquist square-ish input) stays bounded and finite
    BlampClipper<4> b; b.set(-1, 1); b.reset();
    double mx = 0;
    for (int n = 0; n < 1000; ++n) mx = std::max(mx, std::abs(b.process((n % 2 ? 5.0 : -5.0))));
    CHECK(std::isfinite(mx) && mx < 3, "rail-to-rail every sample: peak %.3f", mx);
}

// A clamp that switches a network: the node is clamped (a corner at the node), and the signal we can correct is the
// network's output downstream. Here the network is a trapezoidal one-pole low-pass whose instantaneous gain is b0, so
// the output's slope changes by b0 times the node's. Report the corner on the output, explicitly or measured.
static void downstream() {
    const size_t N = 1 << 16, f0 = 2311;
    const double w = 2 * kPi * (double)f0 / (double)N, amp = 3;
    // one-pole low-pass at about 0.3 of the sample rate, trapezoidal: y = b0 (x + x1) - a1 y1
    const double K = std::tan(kPi * 0.3), b0 = K / (1 + K), a1 = (K - 1) / (K + 1);
    auto run = [&](int mode) {
        CornerCorrector<4> c; c.reset();
        double xp = amp * std::sin(-w), x1 = std::clamp(xp, -1.0, 1.0), y1 = 0;
        std::vector<double> y(N);
        const size_t warm = 2000;
        const int L = CornerCorrector<4>::kLatency;
        for (size_t n = 0; n < N + warm + (size_t)L; ++n) {
            const double x = amp * std::sin(w * ((double)n - (double)warm)), mu = x - xp;
            for (double th : {1.0, -1.0}) {
                if ((xp > th) != (x > th) && th > 0) {
                    const double d = blamp::crossing(xp, x, th), ds = x > th ? -mu : mu;
                    if (mode == 1) c.addCorner(d, b0 * ds); else if (mode == 2) c.addCornerAuto(d);
                }
                if ((xp < th) != (x < th) && th < 0) {
                    const double d = blamp::crossing(xp, x, th), ds = x < th ? -mu : mu;
                    if (mode == 1) c.addCorner(d, b0 * ds); else if (mode == 2) c.addCornerAuto(d);
                }
            }
            const double node = std::clamp(x, -1.0, 1.0);
            const double out = b0 * (node + x1) - a1 * y1;
            x1 = node; y1 = out; xp = x;
            const double v = mode == 0 ? out : c.process(out);
            const long k = (long)n - (long)warm - (mode == 0 ? 0 : L);
            if (k >= 0 && k < (long)N) y[(size_t)k] = v;
        }
        return y;
    };
    const auto t = run(0), e = run(1);
    const double triv = aliasingDb(t, f0, f0), ex = aliasingDb(e, f0, f0);
    std::printf("  clamp into a one-pole network, aliases below f0: uncorrected %.1f dB, corrected downstream %.1f dB\n", triv, ex);
    CHECK(ex < triv - 10, "downstream explicit: %.1f vs %.1f dB", ex, triv);
}

// A topology switch with no memory: above the threshold the stage's gain drops from 1 to 0.25 (a second path takes
// over). The slope change is measured from the output itself (addCornerAuto) and must do as well as the explicit one.
static void topologySwitch() {
    const size_t N = 1 << 16, f0 = 2311;
    const double w = 2 * kPi * (double)f0 / (double)N, amp = 3, g2 = 0.25;
    auto stage = [&](double x) { return x > 1 ? 1 + g2 * (x - 1) : (x < -1 ? -1 + g2 * (x + 1) : x); };
    auto run = [&](int mode) {
        CornerCorrector<2> c; c.reset();
        const int L = CornerCorrector<2>::kLatency;
        const size_t warm = 64;
        double xp = amp * std::sin(w * (-1.0 - (double)warm));
        std::vector<double> y(N);
        for (size_t n = 0; n < N + warm + (size_t)L; ++n) {
            const double x = amp * std::sin(w * ((double)n - (double)warm)), mu = x - xp;
            for (double th : {1.0, -1.0}) {
                const bool was = th > 0 ? xp > th : xp < th, is = th > 0 ? x > th : x < th;
                if (was != is) {
                    const double d = blamp::crossing(xp, x, th), ds = (is ? g2 - 1 : 1 - g2) * mu;
                    if (mode == 1) c.addCorner(d, ds); else if (mode == 2) c.addCornerAuto(d); else if (mode == 3) c.addCornerFit();
                }
            }
            xp = x;
            const double v = mode == 0 ? stage(x) : c.process(stage(x));
            const long k = (long)n - (long)warm - (mode == 0 ? 0 : L);
            if (k >= 0 && k < (long)N) y[(size_t)k] = v;
        }
        return y;
    };
    const auto t = run(0), e = run(1), a = run(2), ft = run(3);
    const double triv = aliasingDb(t, f0), ex = aliasingDb(e, f0), au = aliasingDb(a, f0), fi = aliasingDb(ft, f0);
    std::printf("  topology switch (gain 1 -> 0.25): uncorrected %.1f dB, explicit %.1f dB, measured slope %.1f dB, fitted time and slope %.1f dB\n", triv, ex, au, fi);
    CHECK(ex < triv - 8, "switch explicit: %.1f vs %.1f dB", ex, triv);
    CHECK(au < triv - 8 && std::abs(au - ex) < 3, "switch measured: %.1f vs explicit %.1f dB", au, ex);
    CHECK(fi < triv - 6, "switch fitted: %.1f vs %.1f dB", fi, triv);
}

static void stepCorrection() {
    // a band-limited square from trivial steps: polyBLEP lowers its aliasing
    const size_t N = 1 << 16, f0 = 2311;
    const double period = (double)N / (double)f0;
    auto run = [&](bool corr) {
        CornerCorrector<4> c; c.reset();
        std::vector<double> y(N);
        double prev = 0.25 - 1 / period;   // phase in periods of the previous sample
        const int L = CornerCorrector<4>::kLatency;
        for (size_t n = 0; n < N + 64 + (size_t)L; ++n) {
            const double ph = prev + 1 / period;
            double v = std::fmod(ph, 1.0) < 0.5 ? 1 : -1;
            // the jumps since the previous sample: down at half a period, up at a whole one
            for (double edge : {0.5, 1.0}) {
                const double te = std::floor(prev) + edge;
                if (corr && te > prev && te <= ph) c.addStep((te - prev) * period, edge == 0.5 ? -2.0 : 2.0);
            }
            if (corr) v = c.process(v);
            const long k = (long)n - 64 - (corr ? L : 0);
            if (k >= 0 && k < (long)N) y[(size_t)k] = v;
            prev = ph;
        }
        return y;
    };
    const double t = aliasingDb(run(false), f0), c = aliasingDb(run(true), f0);
    std::printf("  square wave: trivial %.1f dB, polyBLEP-4 %.1f dB\n", t, c);
    CHECK(c < t - 10, "polyBLEP: %.1f vs %.1f dB", c, t);
}

static void noAllocation() {
    BlampClipper<4> b; b.set(-1, 1); b.reset();
    CornerCorrector<2> c; c.reset();
    AllocScope a;
    double acc = 0;
    for (int n = 0; n < 1000; ++n) { acc += b.process(3 * std::sin(0.3 * n)); c.addCornerAuto(0.5); acc += c.process(std::sin(0.2 * n)); }
    CHECK(a.count() == 0 && std::isfinite(acc), "process allocated %ld times", a.count());
}

int main() {
    residuals();
    latency();
    clipper();
    downstream();
    topologySwitch();
    stepCorrection();
    noAllocation();
    return finish("polyblamp");
}
