// Rootstock: guards against bad input and diverging solvers.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
//   sanitize / sanitizeBlock   non-finite input (NaN, +/-Inf from a host or an upstream plug-in) becomes 0, and the
//                              rest is clamped to a ceiling, so one bad sample cannot poison every state in the amp
//   flushDenormal              subnormals to 0 (decaying IIR tails on hosts without FTZ/DAZ)
//   DivergenceGuard            watches an output (or states): if it is non-finite, or beyond a physical bound for a
//                              number of consecutive samples, it calls the caller's reset, mutes, and fades back in
//
// All allocation-free and branch-light. See docs/techniques/guards.md.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace rootstock::dsp {

// std::isfinite can be folded away under -ffast-math; test the exponent bits instead
inline bool isFinite(double x) {
    std::uint64_t b; std::memcpy(&b, &x, sizeof b);
    return ((b >> 52) & 0x7ff) != 0x7ff;
}
inline bool isFinite(float x) {
    std::uint32_t b; std::memcpy(&b, &x, sizeof b);
    return ((b >> 23) & 0xff) != 0xff;
}

template <class T>
inline T sanitize(T x, T ceiling = T(1e6)) {
    if (!isFinite(x)) return T(0);
    return x > ceiling ? ceiling : (x < -ceiling ? -ceiling : x);
}

// in place; returns how many samples were non-finite (for diagnostics)
template <class T>
inline int sanitizeBlock(T* x, int n, T ceiling = T(1e6)) {
    int bad = 0;
    for (int i = 0; i < n; ++i) {
        if (!isFinite(x[i])) { x[i] = T(0); ++bad; }
        else x[i] = x[i] > ceiling ? ceiling : (x[i] < -ceiling ? -ceiling : x[i]);
    }
    return bad;
}

inline double flushDenormal(double x) { return std::abs(x) < 1e-300 ? 0.0 : x; }
inline float flushDenormal(float x) { return std::abs(x) < 1e-37f ? 0.0f : x; }

class DivergenceGuard {
public:
    // bound: the largest physically possible magnitude (a rail, a speaker voltage); hold: consecutive samples beyond it
    // before acting (a non-finite value acts at once); fadeSeconds: the fade back in after a reset
    void prepare(double sampleRate, double bound, int hold = 64, double fadeSeconds = 0.02) {
        lim = bound; holdN = std::max(hold, 1);
        fadeStep = 1 / std::max(1.0, fadeSeconds * sampleRate);
        reset();
    }
    void reset() { over = 0; g = 1; trips = 0; }
    // Check one output sample. On divergence calls resetFn() (which must put the engine back to rest) and returns 0;
    // otherwise returns y times the fade-in gain.
    template <class ResetFn>
    inline double check(double y, ResetFn&& resetFn) {
        const bool bad = !isFinite(y);
        over = (bad || std::abs(y) > lim) ? over + 1 : 0;
        if (bad || over >= holdN) {
            resetFn();
            over = 0; g = 0; ++trips;
            return 0;
        }
        if (g < 1) { g = std::min(1.0, g + fadeStep); return y * g * g * (3 - 2 * g); }
        return y;
    }
    // Check a set of states (no output scaling); true means the caller should reset now.
    inline bool statesDiverged(const double* s, int n) const {
        for (int i = 0; i < n; ++i) if (!isFinite(s[i]) || std::abs(s[i]) > lim * kStateMargin) return true;
        return false;
    }
    int resets() const { return trips; }
    bool fading() const { return g < 1; }
    static constexpr double kStateMargin = 10;

private:
    double lim = 1e3, fadeStep = 1e-3, g = 1;
    int holdN = 64, over = 0, trips = 0;
};

}  // namespace rootstock::dsp
