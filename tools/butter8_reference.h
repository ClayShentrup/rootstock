// The 8th-order Butterworth oversampling filter the amps used before Rootstock (Hanwell, UH-20 and Rindu shared this
// exact code), kept here only as the baseline for the measurements and the benchmark. Not part of rootstock::dsp.
// SPDX-License-Identifier: AGPL-3.0-or-later
#pragma once
#include <cmath>

namespace baseline {
constexpr double kPi = 3.14159265358979323846;
struct Biquad {
    double b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0, z1 = 0, z2 = 0;
    void reset() { z1 = z2 = 0; }
    inline double process(double x) { const double y = b0 * x + z1; z1 = b1 * x - a1 * y + z2; z2 = b2 * x - a2 * y; return y; }
    void lp2(double f, double Q, double fs) {
        const double w = 2 * kPi * f, K = w / std::tan(w / (2 * fs));
        const double n0 = w * w, d0 = w * w, d1 = w / Q, d2 = 1, n = d0 + d1 * K + d2 * K * K;
        b0 = n0 / n; b1 = 2 * n0 / n; b2 = n0 / n; a1 = (2 * d0 - 2 * d2 * K * K) / n; a2 = (d0 - d1 * K + d2 * K * K) / n;
    }
};
struct Butter8 {
    Biquad s[4];
    void set(double f, double fs) { s[0].lp2(f, 0.5098, fs); s[1].lp2(f, 0.6013, fs); s[2].lp2(f, 0.9000, fs); s[3].lp2(f, 2.5629, fs); }
    void reset() { for (auto& b : s) b.reset(); }
    inline double process(double x) { return s[3].process(s[2].process(s[1].process(s[0].process(x)))); }
};
// the amps' usage: zero-stuff into the filter at the high rate (up), filter every high-rate sample and keep one (down)
struct Butter8Oversampler {
    Butter8 u, d;
    int os = 8;
    void prepare(int factor, double hostRate, double cutoff = 19000) { os = factor; u.set(cutoff, hostRate * os); d.set(cutoff, hostRate * os); u.reset(); d.reset(); }
    void reset() { u.reset(); d.reset(); }
    inline void up(double x, double* out) { for (int k = 0; k < os; ++k) out[k] = u.process(k == 0 ? x * os : 0.0); }
    inline double down(const double* in) { double y = 0; for (int k = 0; k < os; ++k) { const double v = d.process(in[k]); if (k == 0) y = v; } return y; }
};
}  // namespace baseline
