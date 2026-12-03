// Rootstock: first-order antiderivative antialiasing (ADAA) for memoryless nonlinearities.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
//     y[n] = (F(x[n]) - F(x[n-1])) / (x[n] - x[n-1])  =  the mean of f over the segment the input just travelled
//
// (Parker, Zavalishin & Le Bihan, DAFx-16; Bilbao, Esqueda, Parker & Valimaki, IEEE SPL 24(7), 2017). It is the
// trivially sampled output of f convolved with a one-sample box: aliasing above the box's first null is suppressed, at the
// price of a half-sample delay and a gentle high-frequency droop (sinc). See docs/techniques/adaa.md.
//
// Two forms:
//   Adaa1<Fn>            a closed-form f with a closed-form antiderivative (tanh, rational and cubic soft clips, hard clip)
//   TabulatedCurve +      a curve sampled on a uniform grid (a circuit's measured or solved transfer curve), interpolated
//   TabulatedAdaa1        linearly; its antiderivative is integrated exactly (piecewise quadratic). The segment mean is
//                         computed locally, so nearly equal inputs need no fallback threshold at all.
//
// Real-time safe: TabulatedCurve allocates only in build()/sample(); process() and mean() never allocate.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

namespace rootstock::dsp {

// --------------------------------------------------------------------------------------------- closed-form curves
// Each provides f(x), F(x) (an antiderivative) and df(x) (the slope, used by the loop solvers in zdf.h).
struct TanhCurve {
    static double f(double x) { return std::tanh(x); }
    // log cosh x, without overflow: |x| + log1p(exp(-2|x|)) - log 2
    static double F(double x) { const double a = std::abs(x); return a + std::log1p(std::exp(-2 * a)) - 0.69314718055994530942; }
    static double df(double x) { const double t = std::tanh(x); return 1 - t * t; }
};
struct HardClipCurve {   // clamp to [-1, 1]
    static double f(double x) { return x < -1 ? -1 : (x > 1 ? 1 : x); }
    static double F(double x) { return std::abs(x) <= 1 ? 0.5 * x * x : std::abs(x) - 0.5; }
    static double df(double x) { return std::abs(x) < 1 ? 1 : 0; }
};
struct RationalCurve {   // x / (1 + |x|)
    static double f(double x) { return x / (1 + std::abs(x)); }
    static double F(double x) { const double a = std::abs(x); return a - std::log1p(a); }
    static double df(double x) { const double d = 1 + std::abs(x); return 1 / (d * d); }
};
struct AlgebraicCurve {   // x / sqrt(1 + x^2)
    static double f(double x) { return x / std::sqrt(1 + x * x); }
    static double F(double x) { return std::sqrt(1 + x * x); }
    static double df(double x) { const double s = 1 + x * x; return 1 / (s * std::sqrt(s)); }
};
struct CubicCurve {   // x - x^3/3 inside |x| <= 1, +/- 2/3 outside (C1 at the knee)
    static double f(double x) { return std::abs(x) <= 1 ? x - x * x * x / 3 : (x > 0 ? 2.0 / 3 : x < 0 ? -2.0 / 3 : x); }   // (a NaN stays NaN)
    static double F(double x) {
        const double a = std::abs(x);
        return a <= 1 ? 0.5 * x * x - x * x * x * x / 12 : 2.0 / 3 * a - 0.25;   // continuous at |x| = 1: 1/2 - 1/12 = 2/3 - 1/4
    }
    static double df(double x) { return std::abs(x) < 1 ? 1 - x * x : 0; }
};

// A curve scaled in and out: g(x) = out * f(x / in). Its antiderivative is out * in * F(x / in).
template <class Fn>
struct Scaled {
    double in = 1, out = 1;
    double f(double x) const { return out * Fn::f(x / in); }
    double F(double x) const { return out * in * Fn::F(x / in); }
    double df(double x) const { return out / in * Fn::df(x / in); }
};

namespace detail {
template <class C> inline double cf(const C& c, double x) { return c.f(x); }
template <class C> inline double cF(const C& c, double x) { return c.F(x); }
}  // namespace detail

// First-order ADAA around a closed-form curve. Fn is either a type with static members (TanhCurve) or an object
// (Scaled<TanhCurve>{...}). Near-equal inputs fall back to f at the midpoint (exact to O(dx^2) and free of the
// cancellation in F(x) - F(x1)); the threshold scales with |x| because F grows like |x|.
template <class Fn>
class Adaa1 {
public:
    Adaa1() { reset(); }
    explicit Adaa1(const Fn& fn) : c(fn) { reset(); }
    Fn& curve() { return c; }
    // start from a resting input x0 (the first output is then exactly f(x0) for a held input)
    void reset(double x0 = 0) { x1 = x0; F1 = detail::cF(c, x0); }
    inline double process(double x) {
        const double dx = x - x1;
        const double Fx = detail::cF(c, x);
        double y;
        if (std::abs(dx) > kEps * (1 + std::abs(x))) y = (Fx - F1) / dx;
        else y = detail::cf(c, 0.5 * (x + x1));
        x1 = x; F1 = Fx;
        return y;
    }
    // the segment mean from a to b without touching the state (for loop solves)
    inline double mean(double a, double b) const {
        const double dx = b - a;
        if (std::abs(dx) > kEps * (1 + std::abs(b))) return (detail::cF(c, b) - detail::cF(c, a)) / dx;
        return detail::cf(c, 0.5 * (a + b));
    }
    double previousInput() const { return x1; }
    static constexpr double kEps = 1e-6;

private:
    Fn c{};
    double x1 = 0, F1 = 0;
};

// --------------------------------------------------------------------------------------------- tabulated curves
class TabulatedCurve {
public:
    enum class Ends { Hold, Extend };   // beyond the table: hold the end values, or continue with the end slopes

    // samples: f at xmin + i (xmax - xmin) / (n - 1), i = 0 .. n-1 (n >= 2). Allocates: call outside the audio thread.
    void build(const double* samples, int n, double xmin, double xmax, Ends ends = Ends::Hold) {
        n = std::max(n, 2);
        y.assign(samples, samples + n);
        x0 = xmin; h = (xmax - xmin) / (n - 1); ih = 1 / h; e = ends;
        P.assign((size_t)n, 0.0);   // P[i] = integral of the interpolant from x0 to node i (trapezoid = exact for linear)
        for (int i = 1; i < n; ++i) P[(size_t)i] = P[(size_t)i - 1] + 0.5 * h * (y[(size_t)i - 1] + y[(size_t)i]);
        sl0 = y[1] - y[0]; sl1 = y[(size_t)n - 1] - y[(size_t)n - 2];
        sl0 *= ih; sl1 *= ih;
    }
    // tabulate a callable on n points of [xmin, xmax]
    template <class Fn>
    void sample(Fn&& fn, int n, double xmin, double xmax, Ends ends = Ends::Hold) {
        std::vector<double> s((size_t)std::max(n, 2));
        for (size_t i = 0; i < s.size(); ++i) s[i] = fn(xmin + (xmax - xmin) * (double)i / (double)(s.size() - 1));
        build(s.data(), (int)s.size(), xmin, xmax, ends);
    }

    int size() const { return (int)y.size(); }
    double xmin() const { return x0; }
    double xmax() const { return x0 + h * (double)(y.size() - 1); }

    // Cast- and index-safe, and NaN-visible: the cell index is taken only when 0 < u < last (negated comparisons, so a NaN
    // u falls to the low branch), and there a NaN input is returned as NaN. No input (NaN, +/-Inf, huge, or a degenerate
    // xmin == xmax table) casts out of int range or reads outside the samples, and a NaN reaches the output, where a
    // divergence guard can see it (mapping it to a finite value would hide a stuck upstream state as a silent DC).
    // Infinities take the end branches and give whatever the arithmetic gives: Hold's f(+/-Inf) is the end value, but
    // mean() with an infinite end is NaN; Extend's f(+/-Inf) is +/-Inf, or NaN where the end slope is 0.

    // the interpolant
    inline double f(double x) const {
        const double u = (x - x0) * ih;
        const int last = (int)y.size() - 1;
        if (!(u > 0)) return x != x ? x : y[0] + (e == Ends::Extend ? sl0 * (x - x0) : 0.0);
        if (u >= last) return y[(size_t)last] + (e == Ends::Extend ? sl1 * (x - xmax()) : 0.0);
        const int i = (int)u; const double t = u - i;
        return y[(size_t)i] + t * (y[(size_t)i + 1] - y[(size_t)i]);
    }
    inline double df(double x) const {
        const double u = (x - x0) * ih;
        const int last = (int)y.size() - 1;
        if (!(u > 0)) return x != x ? x : (e == Ends::Extend ? sl0 : 0.0);
        if (u >= last) return e == Ends::Extend ? sl1 : 0.0;
        const int i = (int)u;
        return (y[(size_t)i + 1] - y[(size_t)i]) * ih;
    }
    // an antiderivative of the interpolant (exact)
    inline double F(double x) const {
        const double u = (x - x0) * ih;
        const int last = (int)y.size() - 1;
        if (!(u > 0)) { if (x != x) return x; const double d = x - x0; return y[0] * d + (e == Ends::Extend ? 0.5 * sl0 * d * d : 0.0); }
        if (u >= last) { const double d = x - xmax(); return P[(size_t)last] + y[(size_t)last] * d + (e == Ends::Extend ? 0.5 * sl1 * d * d : 0.0); }
        const int i = (int)u; const double t = u - i;
        return P[(size_t)i] + h * t * (y[(size_t)i] + 0.5 * t * (y[(size_t)i + 1] - y[(size_t)i]));
    }
    // The exact mean of the interpolant over [a, b]. Inside one linear piece (or one end region) the mean is the value
    // at the midpoint, exactly; across pieces it is the length-weighted mix of the two partial pieces' midpoints plus the
    // whole pieces between, so there is no F(b) - F(a) cancellation when b is close to a.
    inline double mean(double a, double b) const {
        if (a == b) return f(a);
        if (b < a) std::swap(a, b);
        const int last = (int)y.size() - 1;
        auto cell = [&](double x) { const double u = (x - x0) * ih; return !(u >= 0) ? -1 : (u >= last ? last : (int)u); };
        const int ca = cell(a), cb = cell(b);
        if (ca == cb) return f(0.5 * (a + b));
        // boundaries: the right edge of a's cell and the left edge of b's cell
        const double ea = x0 + h * (ca + 1), eb = x0 + h * cb;
        double sum = (ea - a) * f(0.5 * (a + ea)) + (b - eb) * f(0.5 * (eb + b));
        if (cb > ca + 1) sum += P[(size_t)cb] - P[(size_t)ca + 1];
        return sum / (b - a);
    }

private:
    std::vector<double> y, P;
    double x0 = 0, h = 1, ih = 1, sl0 = 0, sl1 = 0;
    Ends e = Ends::Hold;
};

// First-order ADAA through a tabulated curve (the curve is shared, not owned; many processors can read one table).
// process(curve, x) takes the curve per call, for an owner that is copied (an engine snapshotted by a web player: a copied
// pointer would still point at the original's table). The state is the last input only, so a processor must always be given
// the same curve.
class TabulatedAdaa1 {
public:
    explicit TabulatedAdaa1(const TabulatedCurve* curve = nullptr) : c(curve) {}
    void setCurve(const TabulatedCurve* curve) { c = curve; }
    void reset(double x0 = 0) { x1 = x0; }
    inline double process(double x) { return process(*c, x); }
    inline double process(const TabulatedCurve& t, double x) { const double y = t.mean(x1, x); x1 = x; return y; }
    double previousInput() const { return x1; }

private:
    const TabulatedCurve* c = nullptr;
    double x1 = 0;
};

}  // namespace rootstock::dsp
