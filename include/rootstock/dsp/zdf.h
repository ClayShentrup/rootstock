// Rootstock: zero-delay feedback helpers.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// A circuit's feedback loop has no delay. Closing it in discrete time through the previous output (a one-sample delay)
// shifts the loop's phase by w samples-worth, which bends the response near the top of the band and can make a stable
// circuit ring or oscillate (the audit's +2.9 dB at 18 kHz). The fixes, from cheap to exact:
//
//   solveLinearLoop          the loop is linear in its present input: y = G u + S, u = x + beta y  ->  closed form
//                            (Zavalishin, "The Art of VA Filter Design": the instantaneous-response form)
//   solveLoopLinearImplicit  one Newton correction from a prediction, using the loop's instantaneous gain dy/du
//                            (a linearly-implicit / Rosenbrock step: exact for a linear loop, O(error^2) otherwise)
//   solveLoopNewton          the same iterated to a tolerance, with a step limit (the reference)
//   KMethodTable             a feedback path around a tabulated stage, y = T(p + K y): solved offline for every p
//                            into a new explicit table y = H(p) (Borin, De Poli & Rocchesso, IEEE TSAP 8(5), 2000)
//   solveAdaaLoop            ADAA inside the loop: the nonlinearity's segment mean replaces its sample value, and the
//                            implicit equation is solved for the new input (after Holters, "Antiderivative antialiasing
//                            for stateful systems", DAFx-19 / Applied Sciences 10(1), 2020)
//
// The evaluator callables never commit state: they return the output (and slope) the stage WOULD produce for a trial
// input; the caller commits its states once with the final input. See docs/techniques/zero-delay-feedback.md.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

#include "adaa.h"

namespace rootstock::dsp {

struct LoopEval {
    double y;      // the stage's output for the trial input
    double gain;   // dy/du at that input, the states held (the instantaneous gain)
};

struct LoopResult {
    double y;          // the loop's output
    double u;          // the stage's input: x + beta * y (commit the stage with this)
    int iterations;
    bool converged;
};

// y = G u + S with u = x + beta y, exactly. G: the stage's instantaneous gain, S: its state-only part.
inline double solveLinearLoop(double x, double beta, double G, double S) {
    const double den = 1 - beta * G;
    return (G * x + S) / den;
}

// One Newton step on F(y) = y - g(x + beta y) from the guess (e.g. the last output, or a linear prediction).
// eval(u) -> LoopEval. Two evaluations; exact when g is linear in u.
template <class Eval>
inline LoopResult solveLoopLinearImplicit(double x, double beta, double yGuess, Eval&& eval) {
    const double u0 = x + beta * yGuess;
    const LoopEval e = eval(u0);
    const double den = 1 - beta * e.gain;
    double y = yGuess;
    if (std::abs(den) > 1e-12) y = yGuess - (yGuess - e.y) / den;
    else y = e.y;
    return {y, x + beta * y, 1, std::isfinite(y)};
}

// Full Newton to |dy| < tol (absolute), at most maxIter steps of at most maxStep each.
template <class Eval>
inline LoopResult solveLoopNewton(double x, double beta, double yGuess, Eval&& eval, int maxIter = 16, double tol = 1e-12,
                                  double maxStep = 1e300) {
    double y = yGuess;
    for (int it = 1; it <= maxIter; ++it) {
        const LoopEval e = eval(x + beta * y);
        const double F = y - e.y, dF = 1 - beta * e.gain;
        double step = std::abs(dF) > 1e-15 ? F / dF : F;
        step = std::clamp(step, -maxStep, maxStep);
        y -= step;
        if (!std::isfinite(y)) return {yGuess, x + beta * yGuess, it, false};
        if (std::abs(step) <= tol * (1 + std::abs(y))) return {y, x + beta * y, it, true};
    }
    return {y, x + beta * y, maxIter, false};
}

// ---------------------------------------------------------------------------------------- K-method table
// A memoryless stage T in a loop whose instantaneous part is linear: u = p + K y, y = T(u). p collects everything
// already known this sample (input, the linear network's states). If 1 - K T'(u) > 0 everywhere the loop has one
// solution for every p, and y = H(p) is tabulated once (offline, by bracketed Newton): at run time the loop costs one
// table read. H is itself a memoryless curve of p, so it takes ADAA (TabulatedAdaa1) like any other table.
class KMethodTable {
public:
    // T: callable double -> double (with slope dT: callable double -> double); [pmin, pmax] the range of p to cover.
    // Allocates: call outside the audio thread. Returns false if the loop is not well posed somewhere in range.
    template <class Fn, class DFn>
    bool build(Fn&& T, DFn&& dT, double K, double pmin, double pmax, int n, TabulatedCurve::Ends ends = TabulatedCurve::Ends::Extend) {
        k = K;
        std::vector<double> ys((size_t)std::max(n, 2)), us(ys.size());
        posed = true;
        double y = T(pmin);
        for (size_t i = 0; i < ys.size(); ++i) {
            const double p = pmin + (pmax - pmin) * (double)i / (double)(ys.size() - 1);
            // Newton on G(y) = y - T(p + K y), warm-started from the neighbour; bisection safeguard on a bracket
            double lo = -1e6, hi = 1e6;
            for (int it = 0; it < 200; ++it) {
                const double u = p + K * y, g = y - T(u), dg = 1 - K * dT(u);
                if (dg <= 0) posed = false;
                if (g > 0) hi = std::min(hi, y); else lo = std::max(lo, y);
                double yn = dg > 1e-12 ? y - g / dg : 0.5 * (lo + hi);
                if (!(yn > lo && yn < hi)) yn = 0.5 * (lo + hi);
                if (std::abs(yn - y) <= 1e-14 * (1 + std::abs(y))) { y = yn; break; }
                y = yn;
            }
            ys[i] = y; us[i] = p + K * y;
        }
        h.build(ys.data(), (int)ys.size(), pmin, pmax, ends);
        uTab.build(us.data(), (int)us.size(), pmin, pmax, ends);
        return posed;
    }
    double K() const { return k; }
    bool wellPosed() const { return posed; }
    inline double y(double p) const { return h.f(p); }        // the loop's output
    inline double u(double p) const { return uTab.f(p); }     // the stage's input (for committing downstream states)
    const TabulatedCurve& curve() const { return h; }         // y = H(p), for TabulatedAdaa1

private:
    TabulatedCurve h, uTab;
    double k = 0;
    bool posed = true;
};

// ---------------------------------------------------------------------------------------- ADAA inside a loop
// The stage's output this sample is the ADAA mean of f over [uPrev, u] (its value at the half-sample point), and the
// loop is closed through that mean: u = p + K * mean(uPrev, u). Solved by Newton on u; the slope of the mean is
// (f(u) - mean) / (u - uPrev), or f'(mid) / 2 for nearly equal inputs. Curve: anything with f, F and df (adaa.h
// closed forms, Scaled<>, or a TabulatedCurve). The caller then sets uPrev = result.u.
//
// The mean sits half a sample behind u; the linear part that integrates it should treat it as a midpoint value
// (in a trapezoidal integrator, replace (f[n] + f[n-1]) / 2 by the mean, Holters 2019), so the loop gains no extra delay.
template <class Curve>
inline LoopResult solveAdaaLoop(double p, double K, double uPrev, const Curve& c, int maxIter = 12, double tol = 1e-12) {
    auto meanAndSlope = [&](double u, double& m, double& dm) {
        const double d = u - uPrev;
        if (std::abs(d) > 1e-6 * (1 + std::abs(u))) {
            m = (c.F(u) - c.F(uPrev)) / d;
            dm = (c.f(u) - m) / d;
        } else {
            m = c.f(0.5 * (u + uPrev));
            dm = 0.5 * c.df(0.5 * (u + uPrev));
        }
    };
    double u = uPrev;
    double m = 0, dm = 0;
    for (int it = 1; it <= maxIter; ++it) {
        meanAndSlope(u, m, dm);
        const double G = u - p - K * m, dG = 1 - K * dm;
        const double step = std::abs(dG) > 1e-15 ? G / dG : G;
        u -= step;
        if (!std::isfinite(u)) return {0, uPrev, it, false};
        if (std::abs(step) <= tol * (1 + std::abs(u))) { meanAndSlope(u, m, dm); return {m, u, it, true}; }
    }
    meanAndSlope(u, m, dm);
    return {m, u, maxIter, false};
}

}  // namespace rootstock::dsp
