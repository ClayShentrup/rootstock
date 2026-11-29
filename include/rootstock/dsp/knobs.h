// Rootstock: pot laws (tapers) and parameter glide.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// Tapers map knob travel x in [0, 1] to the pot's wiper fraction in [0, 1]. Every law here is smooth (at least C1), so
// there is no slope kink anywhere in the travel: the classic two-segment "15% / 10% audio taper" approximation has a
// 9:1 slope jump at its breakpoint, which is heard as one knob number doing far more than its neighbours.
//
//   AudioTaper(xm, ym)    the exponential law (b^x - 1) / (b - 1) through (xm, ym), e.g. 10% at half travel (b = 81)
//   reverseLog(...)       the mirrored law, 1 - A(1 - x)
//   CustomTaper<N>        any monotone law through fixed points: monotone cubic Hermite (Fritsch & Carlson 1980), C1
//
// Glide moves a parameter toward its target per sample, one-pole (exponential, time constant) or linear (fixed ramp
// time), and says when a coefficient rebuild is due (every `cadence` samples while moving, plus once on arrival), so
// networks are rebuilt at a bounded rate instead of every sample. See docs/techniques/knob-laws-and-glide.md.
#pragma once
#include <algorithm>
#include <cmath>

namespace rootstock::dsp {

inline double linearTaper(double x) { return std::clamp(x, 0.0, 1.0); }

// (b^x - 1) / (b - 1), passing through (0, 0), (xm, ym) and (1, 1). ym < xm: audio (log) taper; ym > xm: the
// reverse; ym == xm: linear. b is solved once in the constructor (not real-time critical, but allocation-free).
class AudioTaper {
public:
    explicit AudioTaper(double xm = 0.5, double ym = 0.1) { set(xm, ym); }
    void set(double xm, double ym) {
        xm = std::clamp(xm, 1e-6, 1 - 1e-6);
        ym = std::clamp(ym, 1e-9, 1 - 1e-9);
        if (std::abs(ym - xm) < 1e-9) { lin = true; return; }
        lin = false;
        // solve g(L) = (e^(L xm) - 1) / (e^L - 1) - ym = 0 for L = ln b (g falls monotonically with L): bisection
        double lo = -200, hi = 200;
        auto g = [&](double L) { return std::abs(L) < 1e-12 ? xm - ym : std::expm1(L * xm) / std::expm1(L) - ym; };
        for (int i = 0; i < 200; ++i) {
            const double mid = 0.5 * (lo + hi);
            if (g(mid) > 0) lo = mid; else hi = mid;   // g decreases with L
        }
        L = 0.5 * (lo + hi);
        den = std::expm1(L);
    }
    inline double operator()(double x) const {
        x = std::clamp(x, 0.0, 1.0);
        return lin ? x : std::expm1(L * x) / den;
    }
    inline double slope(double x) const {
        x = std::clamp(x, 0.0, 1.0);
        return lin ? 1.0 : L * std::exp(L * x) / den;
    }
    double base() const { return lin ? 1.0 : std::exp(L); }

private:
    double L = 0, den = 1;
    bool lin = false;
};

// The mirrored law: reverse-log with (1 - xm, 1 - ym) on the audio one. reverseLog(x, 0.5, 0.1) is 90% at half travel.
inline double reverseLog(const AudioTaper& t, double x) { return 1 - t(1 - std::clamp(x, 0.0, 1.0)); }

// A monotone C1 law through N fixed points (x strictly increasing, y non-decreasing), e.g. a measured pot or a law that
// puts a set of target values at chosen knob numbers. Outside [x0, xN-1] it holds the end values.
template <int N>
class CustomTaper {
    static_assert(N >= 2, "at least two points");

public:
    CustomTaper() = default;
    CustomTaper(const double (&xs)[N], const double (&ys)[N]) { set(xs, ys); }
    void set(const double (&xs)[N], const double (&ys)[N]) {
        for (int i = 0; i < N; ++i) { x[i] = xs[i]; y[i] = ys[i]; }
        double d[N - 1];
        for (int i = 0; i < N - 1; ++i) d[i] = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        m[0] = d[0]; m[N - 1] = d[N - 2];
        for (int i = 1; i < N - 1; ++i) m[i] = (d[i - 1] * d[i] <= 0) ? 0 : 0.5 * (d[i - 1] + d[i]);
        // Fritsch-Carlson: limit the tangents so each piece stays monotone
        for (int i = 0; i < N - 1; ++i) {
            if (d[i] == 0) { m[i] = m[i + 1] = 0; continue; }
            const double a = m[i] / d[i], b = m[i + 1] / d[i], s = a * a + b * b;
            if (s > 9) { const double t = 3 / std::sqrt(s); m[i] = t * a * d[i]; m[i + 1] = t * b * d[i]; }
        }
    }
    inline double operator()(double v) const {
        if (v <= x[0]) return y[0];
        if (v >= x[N - 1]) return y[N - 1];
        int i = 0;
        while (i < N - 2 && v > x[i + 1]) ++i;
        const double h = x[i + 1] - x[i], t = (v - x[i]) / h, t2 = t * t, t3 = t2 * t;
        return (2 * t3 - 3 * t2 + 1) * y[i] + (t3 - 2 * t2 + t) * h * m[i] + (-2 * t3 + 3 * t2) * y[i + 1] + (t3 - t2) * h * m[i + 1];
    }

private:
    double x[N] = {}, y[N] = {}, m[N] = {};
};

// dB helpers for level laws
inline double dbToGain(double db) { return std::pow(10.0, db / 20); }
inline double gainToDb(double g) { return 20 * std::log10(std::max(g, 1e-300)); }

// ---------------------------------------------------------------------------------------- glide
class Glide {
public:
    enum class Mode { OnePole, Linear };
    // seconds: the one-pole time constant, or the linear ramp's duration. cadence: samples between rebuilds while moving.
    void prepare(double sampleRate, double seconds, Mode m = Mode::OnePole, int cadence = 16) {
        mode = m;
        fs = sampleRate;
        T = std::max(seconds, 0.0);
        cad = std::max(cadence, 1);
        a = T > 0 ? 1 - std::exp(-1 / (T * fs)) : 1;
        linLen = std::max(1, (int)std::lround(T * fs));
    }
    // jump without gliding (prepare, preset load)
    void snap(double v) { cur = tgt = start = v; moving = false; due = true; pos = 0; }
    void setTarget(double v) {
        if (v == tgt) return;
        tgt = v; start = cur; pos = 0;
        moving = true;
        count = 0;
        due = true;   // rebuild on the first sample of a move
    }
    // advance one sample; returns the current value
    inline double tick() {
        if (!moving) return cur;
        if (mode == Mode::OnePole) {
            cur += a * (tgt - cur);
            if (std::abs(tgt - cur) <= kSettle * (1 + std::abs(tgt))) { cur = tgt; moving = false; due = true; return cur; }
        } else {
            ++pos;
            if (pos >= linLen) { cur = tgt; moving = false; due = true; return cur; }
            cur = start + (tgt - start) * ((double)pos / linLen);
        }
        if (++count >= cad) { count = 0; due = true; }
        return cur;
    }
    // advance n samples at once (a block-rate parameter)
    inline double advance(int n) { for (int i = 0; i < n && moving; ++i) tick(); return cur; }
    // true once per cadence while moving (and once on arrival): rebuild the networks that depend on this value, then clear
    inline bool rebuildDue() { const bool d = due; due = false; return d; }
    bool isMoving() const { return moving; }
    double value() const { return cur; }
    double target() const { return tgt; }
    static constexpr double kSettle = 1e-6;

private:
    Mode mode = Mode::OnePole;
    double fs = 48000, T = 0.03, a = 1, cur = 0, tgt = 0, start = 0;
    int cad = 16, count = 0, linLen = 1, pos = 0;
    bool moving = false, due = true;
};

}  // namespace rootstock::dsp
