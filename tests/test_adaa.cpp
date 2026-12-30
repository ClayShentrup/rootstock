// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/adaa.h>

#include <limits>

#include "check.h"

using namespace rootstock::dsp;

// the exact mean of f over [a, b] by 8-point Gauss-Legendre (exact to rounding for the short intervals used here)
template <class C>
static double gaussMean(double a, double b) {
    static const double xg[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static const double wg[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    const double m = 0.5 * (a + b), r = 0.5 * (b - a);
    double s = 0;
    for (int i = 0; i < 4; ++i) s += wg[i] * (C::f(m - r * xg[i]) + C::f(m + r * xg[i]));
    return 0.5 * s;
}

template <class C>
static void antiderivativeIsRight(const char* name) {
    double worst = 0;
    for (double x = -6; x <= 6; x += 0.01237) {
        const double h = 1e-5, d = (C::F(x + h) - C::F(x - h)) / (2 * h);
        worst = std::max(worst, std::abs(d - C::f(x)));
        const double dd = (C::f(x + h) - C::f(x - h)) / (2 * h);
        if (std::abs(std::abs(x) - 1) > 1e-3) worst = std::max(worst, 1e-3 * std::abs(dd - C::df(x)));
    }
    CHECK(worst < 1e-6, "%s: F' - f up to %.3g", name, worst);
}

template <class C>
static std::vector<double> drive(int mode, double amp, size_t f0, size_t N, const TabulatedCurve* tab = nullptr) {
    std::vector<double> y(N);
    Adaa1<C> a;
    TabulatedAdaa1 t(tab);
    const double w = 2 * kPi * (double)f0 / (double)N;
    for (size_t n = 0; n < N + 64; ++n) {   // 64 warm-up samples, then one exact period of the FFT length
        const double x = amp * std::sin(w * (double)n);
        const double v = mode == 0 ? C::f(x) : mode == 1 ? a.process(x) : t.process(x);
        if (n >= 64) y[n - 64] = v;
    }
    return y;
}

static void closedForms() {
    antiderivativeIsRight<TanhCurve>("tanh");
    antiderivativeIsRight<HardClipCurve>("hardclip");
    antiderivativeIsRight<RationalCurve>("rational");
    antiderivativeIsRight<AlgebraicCurve>("algebraic");
    antiderivativeIsRight<CubicCurve>("cubic");
    // large arguments: log cosh must not overflow
    CHECK(std::isfinite(TanhCurve::F(800.0)) && std::abs(TanhCurve::F(800.0) - (800 - std::log(2.0))) < 1e-9, "logcosh(800)");

    // a held input gives exactly f(x); a slow ramp gives f at the half-sample point
    Adaa1<TanhCurve> a; a.reset(0.3);
    CHECK_NEAR(a.process(0.3), std::tanh(0.3), 1e-15, "held input");
    double worst = 0, xp = 0.3;
    for (int n = 1; n < 2000; ++n) {
        const double x = 0.3 + 1e-3 * n;
        const double y = a.process(x);
        worst = std::max(worst, std::abs(y - gaussMean<TanhCurve>(xp, x)));
        xp = x;
    }
    CHECK(worst < 1e-12, "slow ramp vs the exact segment mean: %.3g", worst);

    // nearly equal inputs: no cancellation blow-up anywhere near the threshold
    worst = 0;
    for (double x = -5; x < 5; x += 0.1) for (double dx : {1e-15, 1e-12, 1e-9, 1e-7, 1e-6, 1e-5, 1e-3}) {
        Adaa1<TanhCurve> b; b.reset(x);
        worst = std::max(worst, std::abs(b.process(x + dx) - gaussMean<TanhCurve>(x, x + dx)));
    }
    CHECK(worst < 1e-9, "near-equal inputs vs the exact mean: %.3g", worst);

    // Scaled<>: a curve with knees at +/- 2 V and a 3 V ceiling
    Scaled<TanhCurve> sc{2.0, 3.0};
    Adaa1<Scaled<TanhCurve>> s(sc); s.reset(1.0);
    CHECK_NEAR(s.process(1.0), 3 * std::tanh(0.5), 1e-14, "Scaled held");
}

static void aliasing() {
    const size_t N = 1 << 16, f0 = 2311;   // ~1.7 kHz at 48 kHz; odd, so no folded harmonic lands on a harmonic bin
    // all aliases to Nyquist, and the unmasked ones below the fundamental (where ADAA's sinc nulls act most)
    for (double amp : {3.0, 10.0}) {
        const auto t0 = drive<TanhCurve>(0, amp, f0, N), t1 = drive<TanhCurve>(1, amp, f0, N);
        const double triv = aliasingDb(t0, f0), ad = aliasingDb(t1, f0), trivLo = aliasingDb(t0, f0, f0), adLo = aliasingDb(t1, f0, f0);
        CHECK(ad < triv - 4, "tanh x%.0f: ADAA %.1f dB vs trivial %.1f dB", amp, ad, triv);
        CHECK(adLo < trivLo - 10, "tanh x%.0f below f0: ADAA %.1f dB vs trivial %.1f dB", amp, adLo, trivLo);
        std::printf("  tanh drive %.0f at bin %zu/%zu: trivial %.1f dB (below f0 %.1f), ADAA %.1f dB (below f0 %.1f)\n", amp, f0, N, triv, trivLo, ad, adLo);
    }
    const auto h0 = drive<HardClipCurve>(0, 4, f0, N), h1 = drive<HardClipCurve>(1, 4, f0, N);
    const double triv = aliasingDb(h0, f0), ad = aliasingDb(h1, f0), trivLo = aliasingDb(h0, f0, f0), adLo = aliasingDb(h1, f0, f0);
    CHECK(ad < triv - 4, "hard clip x4: ADAA %.1f dB vs trivial %.1f dB", ad, triv);
    CHECK(adLo < trivLo - 10, "hard clip x4 below f0: ADAA %.1f dB vs trivial %.1f dB", adLo, trivLo);
    std::printf("  hard clip x4: trivial %.1f dB (below f0 %.1f), ADAA %.1f dB (below f0 %.1f)\n", triv, trivLo, ad, adLo);
}

static void tables() {
    TabulatedCurve t;
    t.sample([](double x) { return std::tanh(x); }, 4097, -8, 8);
    const double h = 16.0 / 4096;
    double wf = 0, wF = 0;
    for (double x = -7.9; x < 7.9; x += 0.0137) {
        wf = std::max(wf, std::abs(t.f(x) - std::tanh(x)));
        wF = std::max(wF, std::abs((t.F(x) - t.F(0)) - TanhCurve::F(x)));
    }
    CHECK(wf < h * h / 8 * 0.8, "table f: %.3g (linear-interpolation bound %.3g)", wf, h * h / 8);
    CHECK(wF < 1e-5, "table F (integrated): %.3g", wF);

    // the mean equals the divided difference of F when the inputs are far apart ...
    double wm = 0;
    for (double a = -9; a < 9; a += 0.731) for (double b = -9; b < 9; b += 0.613) {
        if (std::abs(a - b) < 0.1) continue;
        wm = std::max(wm, std::abs(t.mean(a, b) - (t.F(b) - t.F(a)) / (b - a)));
    }
    CHECK(wm < 1e-12, "mean vs divided difference: %.3g", wm);
    // ... and stays continuous for nearly equal inputs straddling a node (where F(b) - F(a) would cancel)
    // reference: the two linear pieces integrated independently in long double
    const int ni = 2100;
    const double node = -8 + ni * h;
    const long double yl = t.f(node - h), yn = t.f(node), yr = t.f(node + h);
    double wn = 0;
    for (double e : {1e-16, 1e-13, 1e-10, 1e-7, 1e-4}) {
        const long double a = (long double)node - e, b = (long double)node + 0.5L * e;
        const long double left = (node - a) * (yn + (yl - yn) * (node - a) / (2 * (long double)h));   // f(x) = yn + (yl-yn)(node-x)/h
        const long double right = (b - node) * (yn + (yr - yn) * (b - node) / (2 * (long double)h));
        const double exact = (double)((left + right) / (b - a));
        wn = std::max(wn, std::abs(t.mean((double)a, (double)b) - exact));
    }
    CHECK(wn < 1e-14, "near-equal across a node vs the exact piecewise mean: %.3g", wn);

    // ends: Hold keeps the end value, Extend continues the end slope; the mean is consistent with both
    TabulatedCurve lin;
    lin.sample([](double x) { return 2 * x; }, 3, -1, 1, TabulatedCurve::Ends::Extend);
    CHECK_NEAR(lin.f(3), 6, 1e-12, "Extend f");
    CHECK_NEAR(lin.mean(-3, 5), 2, 1e-12, "Extend mean");
    TabulatedCurve hold;
    hold.sample([](double x) { return 2 * x; }, 3, -1, 1, TabulatedCurve::Ends::Hold);
    CHECK_NEAR(hold.f(3), 2, 1e-12, "Hold f");
    CHECK_NEAR(hold.mean(1, 3), 2, 1e-12, "Hold mean");
    CHECK_NEAR(hold.mean(0, 3), (1 + 2 * 2) / 3.0, 1e-12, "Hold mean across the end");

    // tabulated ADAA reduces aliasing like the closed form
    const size_t N = 1 << 16, f0 = 2311;
    const auto c0 = drive<TanhCurve>(0, 10, f0, N), c1 = drive<TanhCurve>(1, 10, f0, N), c2 = drive<TanhCurve>(2, 10, f0, N, &t);
    const double triv = aliasingDb(c0, f0, f0), ad = aliasingDb(c1, f0, f0), tab = aliasingDb(c2, f0, f0);
    CHECK(tab < triv - 10 && std::abs(tab - ad) < 1.0, "table ADAA %.1f dB vs closed-form %.1f, trivial %.1f dB (below f0)", tab, ad, triv);
    std::printf("  tanh table (4097 points) drive 10, below f0: trivial %.1f dB, closed-form ADAA %.1f, table ADAA %.1f dB\n", triv, ad, tab);

    // the per-call curve gives the same as the stored one (and both the segment mean), on steps tiny, medium and wild
    {
        TabulatedAdaa1 q(&t), r; double prev = 0, worst = 0, worstR = 0; unsigned s = 7;
        for (int n = 0; n < 20000; ++n) {
            s = s * 1664525u + 1013904223u; const double u = (s >> 8) / 16777216.0;
            const double x = n % 3 ? prev + (u - 0.5) * (n % 2 ? 1e-4 : 0.3) : 9 * (u - 0.5);   // tiny, medium and wild steps
            const double a = q.process(x), want = t.mean(prev, x), b2 = r.process(t, x);
            worst = std::max(worst, std::abs(a - want)); worstR = std::max(worstR, std::abs(b2 - a)); prev = x;
        }
        CHECK(worst == 0, "process vs the segment mean: %.2g", worst);
        CHECK(worstR == 0, "process(curve, x) vs the stored curve: %.2g", worstR);
    }

    TabulatedAdaa1 p(&t);
    AllocScope al;
    double acc = 0;
    for (int n = 0; n < 1000; ++n) acc += p.process(5 * std::sin(0.05 * n));
    CHECK(al.count() == 0 && std::isfinite(acc), "process allocated %ld times", al.count());
}

// NaN and out-of-range inputs never cast or index outside the table, and a NaN propagates: it reaches the output (where
// a divergence guard sees it) instead of being mapped to a finite value. Before the guard, (int)NaN indexed at random.
// Run under UBSan with float-cast-overflow (the CI Sanitize job) this is also the "no UB" check.
static void nanAndRange() {
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    for (auto ends : {TabulatedCurve::Ends::Hold, TabulatedCurve::Ends::Extend}) {
        const bool ext = ends == TabulatedCurve::Ends::Extend;
        TabulatedCurve c;
        c.sample([](double x) { return std::tanh(3 * x) + 0.5; }, 257, -2, 2, ends);
        const char* tag = ext ? "Extend" : "Hold";
        CHECK(std::isnan(c.f(nan)) && std::isnan(c.df(nan)) && std::isnan(c.F(nan)), "%s: f, df, F of NaN are NaN", tag);
        CHECK(std::isnan(c.mean(nan, nan)) && std::isnan(c.mean(nan, 1)) && std::isnan(c.mean(1, nan)) && std::isnan(c.mean(-5, nan))
              && std::isnan(c.mean(nan, 5)), "%s: mean with a NaN end is NaN", tag);
        bool fin = true;
        // (Extend's F grows as x^2, so it overflows to Inf past about 1e154: a value, not an index)
        const double big = ext ? 1e100 : 1e300;
        for (double x : {big, -big, 2e9, -2e9, std::nextafter(2.0, 0.0), 2.0, -2.0, std::nextafter(-2.0, 0.0)})
            fin = fin && std::isfinite(c.f(x)) && std::isfinite(c.df(x)) && std::isfinite(c.F(x)) && std::isfinite(c.mean(x, 0.3));
        CHECK(fin, "%s: f, df, F, mean finite for huge and end-adjacent inputs", tag);
        // infinities take the end branches (no cast, no index); the values are whatever the arithmetic gives
        if (ext) CHECK(c.f(inf) == inf && c.f(-inf) == -inf, "Extend: f(+/-Inf) = +/-Inf (sloped ends)");
        else CHECK(c.f(inf) == c.f(2) && c.f(-inf) == c.f(-2) && std::isnan(c.mean(0, inf)), "Hold: f(+/-Inf) = the end values; mean to Inf is NaN");
        // ADAA: a NaN sample comes out as NaN (this sample and the next, whose segment starts at it), then it recovers
        TabulatedAdaa1 p(&c); bool seen = false, after = true;
        for (int n = 0; n < 64; ++n) {
            const double y = p.process(n == 20 ? nan : std::sin(0.3 * n));
            if (n == 20 || n == 21) seen = (n == 20 ? std::isnan(y) : seen && std::isnan(y)); else after = after && std::isfinite(y);
        }
        CHECK(seen && after, "%s: ADAA passes a NaN sample through as NaN, finite before and after", tag);
    }
    {   // Extend with a flat end slope: f(Inf) = y + 0 * Inf is NaN (an Inf input made visible, not hidden)
        TabulatedCurve flatEnd; const double s3[3] = {0, 1, 1}; flatEnd.build(s3, 3, -1, 1, TabulatedCurve::Ends::Extend);
        CHECK(std::isnan(flatEnd.f(inf)), "Extend, flat end slope: f(Inf) is NaN");
    }
    TabulatedCurve flat;
    const double s2[2] = {0.25, 0.75};
    flat.build(s2, 2, 1, 1);
    CHECK(std::isfinite(flat.f(1)) && std::isfinite(flat.f(0)) && std::isfinite(flat.f(2)) && std::isfinite(flat.mean(0, 2)),
          "degenerate table (xmin == xmax) answers finitely");
    // the closed-form curves pass a NaN too (CubicCurve's f gave -2/3)
    CHECK(std::isnan(CubicCurve::f(nan)) && std::isnan(HardClipCurve::f(nan)) && std::isnan(TanhCurve::f(nan)), "closed forms: f(NaN) is NaN");
}

int main() {
    closedForms();
    aliasing();
    tables();
    nanAndRange();
    return finish("adaa");
}
