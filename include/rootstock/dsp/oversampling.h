// Rootstock: polyphase IIR half-band oversampling (2x, 4x, 8x, 16x up and down).
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// Each factor of two is one power-complementary elliptic half-band filter,
//     H(z) = 1/2 [ A0(z^2) + z^-1 A1(z^2) ],   Ab = chains of first-order allpasses (a + z^-1) / (1 + a z^-1) in z^2,
// run in polyphase form at the low rate: one multiply per section per low-rate sample (Valenzuela & Constantinides 1983;
// the structure of de Soras' HIIR, implemented here independently). Coefficients come from tools/design_halfband.py
// (halfband_designs.h); designHalfband() is the same math at run time for unusual host rates.
// See docs/techniques/oversampling-halfband.md for the design, the measurements and the citations.
//
// Real-time safe: prepare() and the designers do no allocation; process calls touch only fixed member arrays.
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>

#include "halfband_designs.h"

namespace rootstock::dsp {

// --------------------------------------------------------------------------------------------- run-time designer
namespace detail {
inline double agm(double a, double b) {
    for (int i = 0; i < 64 && std::abs(a - b) > 1e-16 * a; ++i) { const double m = 0.5 * (a + b); b = std::sqrt(a * b); a = m; }
    return 0.5 * (a + b);
}
// nome q = exp(-pi K(k') / K(k)), with K(k) = pi / (2 AGM(1, k')) and K(k') = pi / (2 AGM(1, k))
inline double nome(double k) {
    const double kp = std::sqrt(1 - k * k);
    return std::exp(-3.14159265358979323846 * agm(1, kp) / agm(1, k));
}
inline void halfbandCoefs(int order, double k, double q, double* a) {
    const double kPi = 3.14159265358979323846;
    for (int i = 1; i <= (order - 1) / 2; ++i) {
        double num = 0, den = 0;
        for (int m = 0; m < 60; ++m) {
            const double t = (m % 2 ? -1 : 1) * std::pow(q, m * (m + 1)) * std::sin((2 * m + 1) * kPi * i / order);
            num += t;
            if (std::abs(t) < 1e-300) break;
        }
        for (int m = 1; m < 60; ++m) {
            const double t = (m % 2 ? -1 : 1) * std::pow(q, m * m) * std::cos(2 * m * kPi * i / order);
            den += t;
            if (std::abs(t) < 1e-300) break;
        }
        const double w = 2 * std::pow(q, 0.25) * num / (1 + 2 * den), w2 = w * w;
        const double x = std::sqrt((1 - w2 * k) * (1 - w2 / k)) / (1 + w2);
        a[i - 1] = (1 - x) / (1 + x);
    }
}
}  // namespace detail

// complex response of one stage at angular frequency w (rad/sample at the stage's high rate)
inline std::complex<double> halfbandResponse(const HalfbandStage& s, double w) {
    const std::complex<double> z2 = std::polar(1.0, -2 * w);
    std::complex<double> a0 = 1, a1 = 1;
    for (int i = 0; i < s.n; ++i) {
        const std::complex<double> sec = (s.a[i] + z2) / (1.0 + s.a[i] * z2);
        if (i % 2 == 0) a0 *= sec; else a1 *= sec;
    }
    return 0.5 * (a0 + std::polar(1.0, -w) * a1);
}

// The smallest odd-order half-band with at least attDb of stopband over a transition tw (0 < tw < 0.5, normalised to
// the stage's high rate: passband edge 0.25 - tw/2, stopband edge 0.25 + tw/2). Matches tools/design_halfband.py.
inline HalfbandStage designHalfband(double attDb, double tw) {
    const double kPi = 3.14159265358979323846;
    tw = std::clamp(tw, 1e-4, 0.4999);
    HalfbandStage s{};
    s.transition = tw;
    const double k = std::pow(std::tan(kPi * (0.25 - tw / 2)), 2), q = detail::nome(k);
    auto stopband = [&](const HalfbandStage& st) {
        double worst = 1e300;
        const double ws = kPi * (0.5 + tw);
        for (int i = 0; i <= 2000; ++i) {
            const double w = ws + (kPi - ws) * i / 2000.0;
            worst = std::min(worst, -20 * std::log10(std::max(1e-300, std::abs(halfbandResponse(st, w)))));
        }
        return worst;
    };
    for (int order = 3; ; order += 2) {
        if ((order - 1) / 2 > kHalfbandMaxCoefs) { s.attenuationDb = stopband(s); return s; }   // capped: best available
        s.n = (order - 1) / 2;
        detail::halfbandCoefs(order, k, q, s.a);
        // quick closed-form screen (k1 ~ 4 q^(N/2)), then the measured response decides
        const double k1 = 4 * std::pow(q, order / 2.0);
        if (10 * std::log10((1 + k1) / k1) < attDb - 3) continue;
        const double att = stopband(s);
        if (att >= attDb) { s.attenuationDb = att; return s; }
    }
}

// a whole cascade for a host rate and passband (Hz): stage j's stopband starts at 2^(j-1) fs - passband
inline HalfbandCascade designHalfbandCascade(double hostRate, double passbandHz, double attDb) {
    HalfbandCascade c{"custom", attDb, {}};
    passbandHz = std::min(passbandHz, 0.49 * hostRate);
    for (int j = 0; j < kHalfbandMaxStages; ++j) {
        const double lo = hostRate * (1 << j);
        c.stage[j] = designHalfband(attDb, (lo - 2 * passbandHz) / (2 * lo));
    }
    return c;
}

// --------------------------------------------------------------------------------------------- one half-band stage
class HalfbandFilter {
public:
    void setDesign(const HalfbandStage& s) {
        n = std::min(s.n, kHalfbandMaxCoefs);
        n0 = (n + 1) / 2; n1 = n / 2;
        for (int i = 0; i < n; ++i) (i % 2 ? a1 : a0)[i / 2] = s.a[i];
        reset();
    }
    void reset() {
        for (int i = 0; i <= kHalfbandMaxCoefs / 2; ++i) z0[i] = z1[i] = 0;
        held = 0;
    }
    // x2 up: one low-rate sample in, two high-rate samples out (gain 1: the zero-stuffing's 1/2 is folded in)
    inline void up(double x, double& out0, double& out1) { run2(x, x, out0, out1); }
    // /2 down: two high-rate samples (x[2m], x[2m+1]) in, one out: 1/2 (A0(x[2m]) + A1(x[2m-1]))
    inline double down(double in0, double in1) {
        double y0, y1;
        run2(in0, in1, y0, y1);
        const double y = 0.5 * (y0 + held);
        held = y1;
        return y;
    }
    int coefficients() const { return n; }

private:
    // both branches at once (independent chains, so the CPU overlaps them). State per branch: z[0] the last input,
    // z[k + 1] the last output of section k, which is also section k + 1's last input (one store per section).
    inline void run2(double v0, double v1, double& o0, double& o1) {
        int k = 0;
        for (; k < n1; ++k) {
            const double y0 = a0[k] * (v0 - z0[k + 1]) + z0[k];
            const double y1 = a1[k] * (v1 - z1[k + 1]) + z1[k];
            z0[k] = v0; z1[k] = v1; v0 = y0; v1 = y1;
        }
        if (k < n0) { const double y0 = a0[k] * (v0 - z0[k + 1]) + z0[k]; z0[k] = v0; v0 = y0; ++k; }
        z0[n0] = v0; z1[n1] = v1;
        o0 = v0; o1 = v1;
    }
    int n = 0, n0 = 0, n1 = 0;
    double a0[kHalfbandMaxCoefs / 2] = {}, a1[kHalfbandMaxCoefs / 2] = {};
    double z0[kHalfbandMaxCoefs / 2 + 1] = {}, z1[kHalfbandMaxCoefs / 2 + 1] = {};
    double held = 0;
};

namespace detail {
inline int stagesFor(int factor) {
    switch (factor) {
        case 1: return 0; case 2: return 1; case 4: return 2; case 8: return 3; case 16: return 4;
        default: return -1;
    }
}
}  // namespace detail

constexpr int kMaxOversampling = 1 << kHalfbandMaxStages;   // 16

// Round an arbitrary factor up to a supported power of two (1, 2, 4, 8, 16).
inline int supportedFactor(int factor) {
    int f = 1;
    while (f < factor && f < kMaxOversampling) f *= 2;
    return f;
}

// --------------------------------------------------------------------------------------------- cascades
// Upsampler: one host-rate sample in, factor() samples out. Replaces "Butter8 up; up.process(k == 0 ? x * OS : 0)".
class Upsampler {
public:
    // factor: 1, 2, 4, 8 or 16 (anything else is rounded up with supportedFactor)
    void prepare(int factor, const HalfbandCascade& design = halfband::standard) {
        os = supportedFactor(factor);
        st = detail::stagesFor(os);
        for (int j = 0; j < st; ++j) f[j].setDesign(design.stage[j]);
    }
    void reset() { for (auto& h : f) h.reset(); }
    int factor() const { return os; }
    inline void process(double x, double* out) {
        if (st == 0) { out[0] = x; return; }
        double b0[kMaxOversampling], b1[kMaxOversampling];
        double* src = b0; double* dst = b1;
        src[0] = x;
        int m = 1;
        for (int j = 0; j < st; ++j) {
            double* d = (j == st - 1) ? out : dst;
            for (int i = 0; i < m; ++i) f[j].up(src[i], d[2 * i], d[2 * i + 1]);
            m *= 2;
            std::swap(src, dst);
        }
    }

private:
    HalfbandFilter f[kHalfbandMaxStages];
    int os = 1, st = 0;
};

// Downsampler: factor() oversampled samples in, one host-rate sample out. Replaces "dn.process(y) for every k, keep k == 0".
class Downsampler {
public:
    void prepare(int factor, const HalfbandCascade& design = halfband::standard) {
        os = supportedFactor(factor);
        st = detail::stagesFor(os);
        for (int j = 0; j < st; ++j) f[j].setDesign(design.stage[j]);
    }
    void reset() { for (auto& h : f) h.reset(); }
    int factor() const { return os; }
    inline double process(const double* in) {
        if (st == 0) return in[0];
        double b0[kMaxOversampling / 2], b1[kMaxOversampling / 2];
        int m = os / 2;
        // the outermost (cheapest) stage reads the input directly
        for (int i = 0; i < m; ++i) b0[i] = f[st - 1].down(in[2 * i], in[2 * i + 1]);
        double* src = b0; double* dst = b1;
        for (int j = st - 2; j >= 0; --j) {
            m /= 2;
            for (int i = 0; i < m; ++i) dst[i] = f[j].down(src[2 * i], src[2 * i + 1]);
            std::swap(src, dst);
        }
        return src[0];
    }

private:
    HalfbandFilter f[kHalfbandMaxStages];
    int os = 1, st = 0;
};

// The pair, for the common "up, run the nonlinear circuit at the high rate, down" loop:
//     double hi[kMaxOversampling]; ovs.up(x, hi); for (int k = 0; k < ovs.factor(); ++k) hi[k] = circuit(hi[k]); y = ovs.down(hi);
class Oversampler {
public:
    void prepare(int factor, const HalfbandCascade& design = halfband::standard) { u.prepare(factor, design); d.prepare(factor, design); }
    void reset() { u.reset(); d.reset(); }
    int factor() const { return u.factor(); }
    inline void up(double x, double* out) { u.process(x, out); }
    inline double down(const double* in) { return d.process(in); }
    Upsampler& upsampler() { return u; }
    Downsampler& downsampler() { return d; }

private:
    Upsampler u;
    Downsampler d;
};

// The cascade's equivalent filter (the same for up and down), evaluated at hz for a host rate. Its group delay in
// host-rate samples is what a dry path must be delayed by to line up with an oversampled one.
inline std::complex<double> cascadeResponse(const HalfbandCascade& c, int factor, double hz, double hostRate) {
    const int st = detail::stagesFor(supportedFactor(factor));
    std::complex<double> h = 1;
    for (int j = 0; j < st; ++j) h *= halfbandResponse(c.stage[j], 2 * 3.14159265358979323846 * hz / (hostRate * (2 << j)));
    return h;
}
inline double cascadeGroupDelay(const HalfbandCascade& c, int factor, double hz, double hostRate) {
    const double dh = std::max(0.01, hz * 1e-4);
    const double lo = std::max(0.0, hz - dh), hi = hz + dh;
    double p = std::arg(cascadeResponse(c, factor, hi, hostRate) / cascadeResponse(c, factor, lo, hostRate));
    return -p / (2 * 3.14159265358979323846 * (hi - lo) / hostRate);   // in host-rate samples
}

}  // namespace rootstock::dsp
