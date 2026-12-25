// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/jfet.h>

#include <algorithm>

#include "check.h"
#include "data/jfet_ngspice.h"

using namespace rootstock::dsp;

// a soft-knee card (Z = 10) to exercise the fast path's long knee table
struct SoftKneeCard {
    static constexpr double beta = 1.304e-3, vto = -0.5961, lambda = 2.8e-3, vst = 0.051704, z = 10.0, xi = 1000.0, vbi = 0.5;
};

static ParkerSkellernParams cardFrom(const double* c) { return {c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8], c[9]}; }

// ---------------------------------------------------------------------------------------------- ngspice's level 2
// The committed sweeps are ngspice's own NJF level=2 device (tools/jfet_spice.py). ngspice zeroes the current below
// Vgs - Vto < -10 Vst (a step under 1e-14 A); there the C++ continues the exponential, so the comparison is absolute.
template <size_t N>
static void matchesSpice(const char* name, const double* card, const JfetSpicePoint (&pts)[N]) {
    const ParkerSkellernParams p = cardFrom(card);
    const ParkerSkellern m(p);
    double worstRel = 0, worstCut = 0;
    size_t n = 0;
    for (const auto& q : pts) {
        // in reverse mode the controlling junction is the gate-drain one
        const double vc = q.vds >= 0 ? q.vgs : q.vgs - q.vds, vstE = p.vst * (1 + p.mvst * std::abs(q.vds));
        const double id = m.id(q.vgs, q.vds);
        if ((vc - p.vto) / vstE < -10) { worstCut = std::max(worstCut, std::abs(id - q.id)); continue; }
        if (std::abs(q.id) < 1e-18) { worstCut = std::max(worstCut, std::abs(id - q.id)); continue; }
        worstRel = std::max(worstRel, std::abs(id - q.id) / std::abs(q.id));
        ++n;
    }
    std::printf("%s vs ngspice level 2: %zu points, worst relative error %.3g; below ngspice's cutoff, worst |dId| %.3g A\n",
                name, n, worstRel, worstCut);
    CHECK(worstRel < 1e-11, "%s: relative error vs ngspice %.3g", name, worstRel);
    CHECK(worstCut < 1e-14, "%s: absolute error below ngspice's -10 Vst cutoff %.3g A", name, worstCut);
}

// ---------------------------------------------------------------------------------------------- derivatives
template <class M>
static void derivativesAreExact(const char* name, const M& m) {
    double worst = 0;
    for (double vgs = -1.4; vgs <= 0.5; vgs += 0.0137)
        for (double vds : {-3.0, -0.4, -0.02, 0.013, 0.05, 0.2, 0.45, 0.8, 1.5, 4.0, 12.0, 30.0}) {
            const double h = 1e-6;
            const JfetEval e = m.eval(vgs, vds);
            const double gm = (m.id(vgs + h, vds) - m.id(vgs - h, vds)) / (2 * h);
            const double gds = (m.id(vgs, vds + h) - m.id(vgs, vds - h)) / (2 * h);
            const double scale = 1e-6 + std::abs(e.gm) + std::abs(e.gds);
            worst = std::max({worst, std::abs(gm - e.gm) / scale, std::abs(gds - e.gds) / scale});
        }
    CHECK(worst < 1e-7, "%s: analytic gm/gds vs central differences, worst %.3g", name, worst);
}

// ---------------------------------------------------------------------------------------------- continuity
// One-sided limits of f, f' and f'' at x0 along a line. f and f' come analytically at x0 -/+ d and are carried to x0 by
// Taylor steps (error O(d^2 f'') and O(d^2 f''')); f'' is a one-sided difference of analytic slopes, taken away from x0.
// A smooth f joins to rounding; a jump shows as a left/right difference that does not shrink with d.
struct Sides { double v[2], d1[2], d2[2]; };
template <class F>   // F(x) -> {value, slope}
static Sides sides(F f, double x0, double d = 1e-8, double h = 1e-8) {
    Sides s{};
    for (int k = 0; k < 2; ++k) {
        const double sg = k ? 1 : -1, x = x0 + sg * d, xo = x + sg * h;
        const auto a = f(x), b = f(xo);
        s.d2[k] = (b.second - a.second) / (xo - x);
        s.d1[k] = a.second - sg * d * s.d2[k];
        s.v[k] = a.first - sg * d * a.second + 0.5 * d * d * s.d2[k];
    }
    return s;
}
static bool joins(const Sides& s, double tv, double t1, double t2, double* jump2 = nullptr) {
    if (jump2) *jump2 = std::abs(s.d2[1] - s.d2[0]);
    return std::abs(s.v[1] - s.v[0]) <= tv && std::abs(s.d1[1] - s.d1[0]) <= t1 && std::abs(s.d2[1] - s.d2[0]) <= t2;
}

static void continuity() {
    const ParkerSkellern ps(j201::kSmooth);
    const ShichmanHodges l1(j201::kLevel1);
    const double beta = j201::kSmooth.beta, vto = j201::kSmooth.vto;
    auto alongVgs = [](const auto& m, double vds) { return [&m, vds](double v) { const JfetEval e = m.eval(v, vds); return std::make_pair(e.id, e.gm); }; };
    auto alongVds = [](const auto& m, double vgs) { return [&m, vgs](double v) { const JfetEval e = m.eval(vgs, v); return std::make_pair(e.id, e.gds); }; };
    // the tolerances: d = h = 1e-8 V, so a smooth f'' moves by ~|f'''| 4e-8 between the sides (the knee's f''' ~ 0.3 S/V^2
    // at Vgt 0.1 V: 1.2e-8); level 1's jumps are 2 Beta = 2.6e-3
    const double tv = 1e-15, t1 = 1e-11, t2 = 1e-5 * beta;

    // 1. threshold, Vgs = Vto (level 1's cutoff corner; also the softplus's branch point x = 0)
    for (double vds : {0.05, 0.3, 1.0, 10.0}) {
        double j1, j2;
        const bool smooth = joins(sides(alongVgs(ps, vds), vto), tv, t1, t2, &j1);
        const bool level1 = joins(sides(alongVgs(l1, vds), vto), tv, t1, t2, &j2);
        CHECK(smooth, "Parker-Skellern at Vgs = Vto, Vds %.2f: f'' jump %.3g", vds, j1);
        // the test can see a jump: level 1's curvature jumps by 2 Beta (1 + Lambda Vds) at threshold, in saturation
        if (vds >= 0.3) CHECK(!level1 && std::abs(j2 - 2 * beta * (1 + j201::kLevel1.lambda * vds)) < 1e-3 * beta, "level 1 at Vto: jump %.4g", j2);
    }
    // 2. the triode/saturation knee, Vds = Vgt (level 1's linear/saturation boundary, Vds = Vov)
    for (double vgs : {-0.5, -0.3, 0.0, 0.3}) {
        const double vov = vgs - vto;
        double j1, j2;
        CHECK(joins(sides(alongVds(ps, vgs), ps.vgt(vgs)), tv, t1, t2, &j1), "Parker-Skellern at the knee, Vgs %.2f: f'' jump %.3g", vgs, j1);
        CHECK(joins(sides(alongVds(ps, vgs), vov), tv, t1, t2, &j1), "Parker-Skellern at Vds = Vov, Vgs %.2f: f'' jump %.3g", vgs, j1);
        CHECK(!joins(sides(alongVds(l1, vgs), vov), tv, t1, t2, &j2), "level 1's knee is C1 only (jump %.3g)", j2);
    }
    // 3. Vds = 0 (source/drain swap): value and both first derivatives continuous (C1), as in ngspice. f'' along Vds jumps
    //    there by |4 Beta (1 - sigma(x)) - 4 Lambda gds(0)|, x = (Vgs - Vto)/Vst: only the Lambda term far above threshold,
    //    and 4 Beta deep below it (inside a window |Vds| < Vgt, a millivolt or less there)
    for (double vgs : {-0.8, -0.6, -0.4, 0.0}) {
        double j;
        const Sides s = sides(alongVds(ps, vgs), 0.0);
        joins(s, 0, 0, 0, &j);
        CHECK(std::abs(s.v[1] - s.v[0]) < tv && std::abs(s.d1[1] - s.d1[0]) < t1, "Vds = 0 at Vgs %.2f: id %.3g/%.3g gds %.9g/%.9g",
              vgs, s.v[0], s.v[1], s.d1[0], s.d1[1]);
        const double e = 1e-10, gmL = ps.eval(vgs, -e).gm, gmR = ps.eval(vgs, e).gm;
        CHECK(std::abs(gmR - gmL) < 1e-8 * beta, "gm across Vds = 0 at Vgs %.2f: %.6g / %.6g", vgs, gmL, gmR);
        const double x = (vgs - vto) / j201::kSmooth.vst, sg = 1 / (1 + std::exp(-x));
        const double want = std::abs(4 * beta * (1 - sg) - 4 * j201::kSmooth.lambda * ps.eval(vgs, 0).gds);
        CHECK(std::abs(j - want) < 1e-3 * want + 1e-6 * beta, "f'' jump at Vds = 0, Vgs %.2f: %.6g, expected %.6g", vgs, j, want);
        std::printf("Vds = 0, Vgs %.2f: C1; f'' along Vds jumps %.4g (x Beta %.3g)\n", vgs, j, j / beta);
    }
    // 4. everywhere else (no regions): sweep f'' along Vgs and Vds for jumps between neighbours 1e-4 V apart
    double worst = 0;
    for (double vds : {0.02, 0.2, 2.0, 20.0})
        for (double v = -1.3; v < 0.6; v += 1e-4) {
            const auto f = alongVgs(ps, vds);
            const double c0 = (f(v + 1e-6).second - f(v - 1e-6).second) / 2e-6, c1 = (f(v + 1.0001e-4).second - f(v + 0.9999e-4).second) / 2e-8;
            worst = std::max(worst, std::abs(c1 - c0));
        }
    CHECK(worst < 0.02 * beta, "f'' along Vgs moves at most %.3g (x Beta %.3g) per 1e-4 V", worst, worst / beta);
    // 5. deep cutoff: the current falls smoothly to underflow (no floor, no step), at 60 mV/decade
    const double a = ps.id(vto - 0.6, 5), b = ps.id(vto - 0.66, 5);
    const double mvPerDecade = 60 / std::log10(a / b);
    CHECK(std::abs(mvPerDecade - std::log(10.0) * j201::kSmooth.vst / 2 * 1e3) < 0.01, "subthreshold slope %.4f mV/decade", mvPerDecade);
    CHECK(ps.id(-40, 5) == 0 && ps.eval(-40, 5).gm == 0 && ps.id(vto - 1.5, 5) > 0, "underflow");
}

// ---------------------------------------------------------------------------------------------- level 1 above threshold
static void matchesLevel1() {
    const ParkerSkellern ps(j201::kSmooth);
    const ShichmanHodges l1(j201::kLevel1);
    const double idss = l1.id(0, 10);
    double maxAbs = 0, maxRel10 = 0, maxRel25 = 0, maxGm10 = 0, far = 0;
    for (double vds : {0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2, 2.0, 5.0, 10.0, 20.0})
        for (double vgs = -1.5; vgs <= 0.3; vgs += 0.001) {
            const JfetEval a = ps.eval(vgs, vds), b = l1.eval(vgs, vds);
            maxAbs = std::max(maxAbs, std::abs(a.id - b.id));
            if (vds >= 5) {   // the saturated transfer curve
                if (b.id >= 0.10 * idss) { maxRel10 = std::max(maxRel10, std::abs(a.id / b.id - 1)); maxGm10 = std::max(maxGm10, std::abs(a.gm / b.gm - 1)); }
                if (b.id >= 0.25 * idss) maxRel25 = std::max(maxRel25, std::abs(a.id / b.id - 1));
                if (vgs - j201::kLevel1.vto >= 0.5) far = std::max(far, std::abs(a.id / b.id - 1));
            }
        }
    std::printf("vs level 1: max |dId| %.3f%% of IDSS anywhere; saturated transfer: Id >= 10%% IDSS %.3f%%, >= 25%% IDSS %.4f%%, "
                "gm (Id >= 10%%) %.3f%%; Vov >= 0.5 V %.2g\n", 100 * maxAbs / idss, 100 * maxRel10, 100 * maxRel25, 100 * maxGm10, far);
    CHECK(maxAbs < 0.008 * idss, "max |dId| vs level 1: %.4g%% of IDSS", 100 * maxAbs / idss);
    CHECK(maxRel10 < 0.016, "saturated, Id >= 10%% IDSS: %.4g%%", 100 * maxRel10);
    CHECK(maxRel25 < 0.002, "saturated, Id >= 25%% IDSS: %.4g%%", 100 * maxRel25);
    CHECK(far < 2e-5, "far above threshold the models agree: %.3g", far);
    // the datasheet (Fairchild/onsemi J201): IDSS 0.2-1.0 mA, VGS(off) -0.3..-1.5 V at 10 nA (VDS 20 V), yfs >= 0.5 mS
    const double i20 = ps.id(0, 20);
    CHECK(i20 > 0.2e-3 && i20 < 1.0e-3, "IDSS %.4g mA", i20 * 1e3);
    double lo = -3, hi = 0;
    for (int i = 0; i < 100; ++i) { const double m = 0.5 * (lo + hi); (ps.id(m, 20) < 1e-8 ? lo : hi) = m; }
    std::printf("datasheet: IDSS %.4f mA, VGS(off) at 10 nA %.4f V (level 1: %.4f V), yfs %.3f mS\n", i20 * 1e3, lo,
                j201::kLevel1.vto + std::sqrt(1e-8 / (j201::kLevel1.beta * (1 + 20 * j201::kLevel1.lambda))), ps.eval(0, 20).gm * 1e3);
    CHECK(lo < -0.3 && lo > -1.5, "VGS(off) at 10 nA: %.4f V", lo);
    CHECK(ps.eval(0, 20).gm >= 0.5e-3, "yfs %.4g mS", ps.eval(0, 20).gm * 1e3);
}

// ---------------------------------------------------------------------------------------------- antiderivative
static void antiderivative() {
    const ParkerSkellern ps(j201::kSmooth);
    const double vst = j201::kSmooth.vst, vto = j201::kSmooth.vto;
    double worst = 0, worstSwitch = 0;
    for (double v = -2.0; v <= 1.0; v += 0.00731) {
        const double h = 1e-5, d = (ps.saturationIntegral(v + h) - ps.saturationIntegral(v - h)) / (2 * h);
        worst = std::max(worst, std::abs(d - ps.saturationCurrent(v)) / (1e-9 + ps.saturationCurrent(v)));
    }
    CHECK(worst < 1e-6, "F' = Beta Vgt^2: worst relative %.3g", worst);
    // the two series meet at u = -1.5: no step in F (absolute, relative to F's scale Beta Vst^3) or in F'
    const double u0 = vto - 1.5 * vst, scale = j201::kSmooth.beta * vst * vst * vst;
    for (double e : {1e-12, 1e-9, 1e-6}) {
        worstSwitch = std::max(worstSwitch, std::abs(ps.saturationIntegral(u0 + e) - ps.saturationIntegral(u0 - e) - 2 * e * ps.saturationCurrent(u0)) / scale);
    }
    CHECK(worstSwitch < 2e-15, "F at its series switch: step %.3g (x Beta Vst^3)", worstSwitch);
    // against a composite Gauss-Legendre integral of Beta Vgt^2 from deep cutoff
    static const double xg[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
    static const double wg[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
    double acc = 0, a = vto - 40 * vst, wq = 0;
    for (int k = 0; k < 4000; ++k) {
        const double b = a + 0.001, m = 0.5 * (a + b), r = 0.5 * (b - a);
        for (int i = 0; i < 4; ++i) acc += r * wg[i] * (ps.saturationCurrent(m - r * xg[i]) + ps.saturationCurrent(m + r * xg[i]));
        a = b;
        if (k % 97 == 0) wq = std::max(wq, std::abs(ps.saturationIntegral(b) - ps.saturationIntegral(vto - 40 * vst) - acc) / (scale + std::abs(acc)));
    }
    CHECK(wq < 1e-12, "F against quadrature: worst relative %.3g", wq);
    // far above threshold ln^2(1 + e^u) = u^2 + O(u e^-u), and G(u) = u^3/3 + 2 zeta(3) + O(u e^-u)
    const double vov = 0.8, F = ps.saturationIntegral(vto + vov);
    CHECK(std::abs(F / (j201::kSmooth.beta * (vov * vov * vov / 3 + 2 * 1.2020569031595942854 * vst * vst * vst)) - 1) < 1e-7,
          "asymptote %.12g", F);
    // the curvature bound: d^2 (Beta Vgt^2) / dVgs^2 = 2 Beta (sigma^2 + (Vgt/Vst) sigma (1 - sigma)) peaks at 1.0453 x 2 Beta
    double cmax = 0, cerr = 0;
    for (double v = vto - 0.3; v < vto + 0.6; v += 1e-4) {
        const double x = (v - vto) / vst, sg = 1 / (1 + std::exp(-x)), c = 2 * j201::kSmooth.beta * (sg * sg + ps.vgt(v) / vst * sg * (1 - sg));
        const double h = 1e-5, fd = (ps.saturationCurrent(v + h) - 2 * ps.saturationCurrent(v) + ps.saturationCurrent(v - h)) / (h * h);
        cerr = std::max(cerr, std::abs(fd - c));
        cmax = std::max(cmax, c);
    }
    CHECK(cerr < 1e-4 * j201::kSmooth.beta, "curvature formula vs second differences: %.3g", cerr);
    CHECK(cmax <= ps.saturationCurvatureBound() && cmax > ps.saturationCurvatureBound() * (1 - 1e-7), "curvature bound %.9g vs %.9g", cmax, ps.saturationCurvatureBound());
    // inverse of the saturation current
    double wi = 0;
    for (double i : {1e-12, 1e-9, 1e-6, 1e-4, 4e-4, 2e-3}) wi = std::max(wi, std::abs(ps.saturationCurrent(ps.saturationVgs(i)) / i - 1));
    CHECK(wi < 1e-11, "saturationVgs inverts saturationCurrent: %.3g", wi);
}

// ---------------------------------------------------------------------------------------------- the fast path
template <class Card>
static void fastPath(const char* name) {
    static const FastParkerSkellern<Card> fs;   // holds its knee table: one per card, as in a kit
    const ParkerSkellern ps(paramsOf<Card>());
    const double idss = ps.id(0, 10);
    // 1. against the exact model: relative where Id > 0.1% of IDSS, absolute everywhere
    double fwd = 0, all = 0, abs = 0, gmw = 0;
    for (double vgs = -1.6; vgs <= 0.5; vgs += 0.000731)
        for (double vds = -2.0; vds <= 30.0; vds += 0.01313) {
            const JfetEval a = ps.eval(vgs, vds), b = fs.eval(vgs, vds);
            abs = std::max(abs, std::abs(a.id - b.id) / idss);
            if (std::abs(a.id) < 1e-3 * idss) continue;
            const double e = std::abs(b.id / a.id - 1);
            all = std::max(all, e);
            if (vds >= 0 && vgs <= 0.3) fwd = std::max(fwd, e);
            gmw = std::max(gmw, std::abs(b.gm - a.gm) / (std::abs(a.gm) + 1e-3 * idss));
        }
    std::printf("fast %s vs exact: Id within %.3g (Vds >= 0, Vgs <= 0.3 V), %.3g (anywhere), where Id > 0.1%% IDSS; |dId| <= "
                "%.3g IDSS anywhere; gm within %.3g\n", name, fwd, all, abs, gmw);
    CHECK(fwd <= 1e-6, "%s fast path, forward: %.3g", name, fwd);
    CHECK(all <= 2e-6 && abs <= 2e-6, "%s fast path, anywhere: %.3g relative, %.3g of IDSS", name, all, abs);
    // 2. gm and gds are the derivatives of the function the fast path computes
    double cons = 0;
    for (double vgs = -1.4; vgs <= 0.5; vgs += 0.0173)
        for (double vds : {-1.0, 0.003, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 12.0, 25.0}) {
            const double h = 1e-7;
            const JfetEval e = fs.eval(vgs, vds);
            const double gm = (fs.id(vgs + h, vds) - fs.id(vgs - h, vds)) / (2 * h), gds = (fs.id(vgs, vds + h) - fs.id(vgs, vds - h)) / (2 * h);
            const double sc = 1e-6 + std::abs(e.gm) + std::abs(e.gds);
            cons = std::max({cons, std::abs(gm - e.gm) / sc, std::abs(gds - e.gds) / sc});
        }
    CHECK(cons < 1e-6, "%s fast path: gm/gds vs its own differences %.3g", name, cons);
    // 3. C1 everywhere: fine sweeps across every switch (table cells, u = +/-40, the tail, a = 4, kneeEnd, Vds = 0).
    //    Between neighbours delta apart a C1 function moves by its trapezoidal slope to O(delta^3 f''') and its slope by
    //    O(delta f''); a step in either would stand out by orders of magnitude.
    double stepV = 0, stepD = 0;
    const double d = 2e-6;
    auto sweepVgs = [&](double vds, double lo, double hi) {
        JfetEval p = fs.eval(lo, vds);
        for (double v = lo + d; v <= hi; v += d) {
            const JfetEval c = fs.eval(v, vds);
            stepV = std::max(stepV, std::abs(c.id - p.id - 0.5 * d * (c.gm + p.gm)) / idss);
            stepD = std::max(stepD, std::abs(c.gm - p.gm) / (Card::beta * d));
            p = c;
        }
    };
    auto sweepVds = [&](double vgs, double lo, double hi) {
        JfetEval p = fs.eval(vgs, lo);
        for (double v = lo + d; v <= hi; v += d) {
            const JfetEval c = fs.eval(vgs, v);
            stepV = std::max(stepV, std::abs(c.id - p.id - 0.5 * d * (c.gds + p.gds)) / idss);
            stepD = std::max(stepD, std::abs(c.gds - p.gds) / (Card::beta * d));
            p = c;
        }
    };
    const double vto = Card::vto, vst = Card::vst;
    for (double vds : {0.01, 0.3, 10.0}) {
        sweepVgs(vds, vto - 42.5 * vst, vto - 39.5 * vst);   // the tail and the lower end of the table
        sweepVgs(vds, vto + 39.5 * vst, vto + 40.5 * vst);   // the upper end
        sweepVgs(vds, vto - 1.0 * vst, vto + 1.0 * vst);     // 16 cells around threshold
    }
    for (double vgs : {-0.55, -0.3, 0.0, 0.3}) sweepVds(vgs, -0.01, ps.vgt(vgs) * (fs.kneeEnd() + 2));   // a = 0 .. past kneeEnd
    std::printf("fast %s: C1 sweeps: worst trapezoid residual %.3g IDSS, worst slope change %.3g Beta per step (kneeEnd %.1f)\n",
                name, stepV, stepD, fs.kneeEnd());
    CHECK(stepV < 1e-12, "%s fast path: a value step %.3g IDSS", name, stepV);
    CHECK(stepD < 2000, "%s fast path: a slope step %.3g Beta x delta", name, stepD);
    // 4. the knee's tail, from a = Vds / Vsat = 4 to 1e9: the current less its channel-length slope, against its own value far into
    //    saturation, so the u table's error (the same at both) cancels and only the knee's is left. A knee cut off at kneeEnd() misses by
    //    up to 5e-7 for a long knee (Z = 8), inside the limits above, and a stage near saturation reads that as harmonics.
    double tail = 0, tailAt = 0, slope = 0, last = 0, back = 0;
    for (double vgs : {-0.7, -0.5, -0.3, 0.0, 0.3}) {
        const double far = 1e9;
        auto H = [&](const auto& m, double vds) { return m.id(vgs, vds) / (1 + Card::lambda * vds) / (m.id(vgs, far) / (1 + Card::lambda * far)); };
        last = 0;
        for (double vds = ps.vgt(vgs) * 2; vds < 1e6; vds *= 1.0037) {
            const double e = std::abs(H(fs, vds) - H(ps, vds)); if (e > tail) { tail = e; tailAt = vds / ps.vgt(vgs); }
            const JfetEval x = ps.eval(vgs, vds), y = fs.eval(vgs, vds); slope = std::max(slope, std::abs(x.gds - y.gds) / (x.id / vds));
            const double h = H(fs, vds); back = std::max(back, last - h); last = h;
        }
    }
    std::printf("fast %s: the knee's tail within %.3g (at Vds / Vgt %.3g), its slope within %.3g of Id / Vds, never falling by over %.3g\n", name, tail, tailAt, slope, back);
    CHECK(tail < 2e-9, "%s fast path: the knee's tail %.3g off the exact one", name, tail);
    CHECK(slope < 5e-8, "%s fast path: the knee's tail, its slope %.3g off", name, slope);
    CHECK(back < 1e-13, "%s fast path: the knee's tail falls by %.3g", name, back);
    // 5. a NaN in either voltage stays NaN (under a sanitizer build: and reads nothing outside the tables)
    const double nan = std::nan("");
    CHECK(std::isnan(fs.id(nan, 5)) && std::isnan(fs.id(-0.3, nan)) && std::isnan(fs.id(nan, nan)), "%s fast path: a NaN voltage gives a number", name);
    AllocScope al;
    double acc = 0;
    for (int i = 0; i < 10000; ++i) acc += fs.eval(-1.5 + 2e-4 * i, -1 + 3e-3 * i).gds;
    CHECK(al.count() == 0 && std::isfinite(acc), "%s fast path allocates (%ld)", name, al.count());
}

static void realtime() {
    const ParkerSkellern ps(j201::kSmooth), gen(cardFrom(kGeneralCard));
    const ShichmanHodges l1(j201::kLevel1);
    AllocScope a;
    double s = 0;
    for (int i = 0; i < 10000; ++i) {
        const double v = -1.5 + 2e-4 * i, d = -1 + 1e-3 * i;
        s += ps.eval(v, d).id + gen.eval(v, d).gds + l1.eval(v, d).gm + ps.saturationIntegral(v);
    }
    CHECK(a.count() == 0 && std::isfinite(s), "no allocation (%ld)", a.count());
    // non-finite inputs do not hang or crash
    CHECK(!std::isfinite(ps.id(std::nan(""), 1)) || ps.id(std::nan(""), 1) == 0, "NaN in");
}

int main() {
    matchesSpice("J201", kJ201Card, kJ201Spice);
    matchesSpice("general card", kGeneralCard, kGeneralSpice);
    matchesSpice("J201 measured knee", kJ201MCard, kJ201MSpice);
    derivativesAreExact("Parker-Skellern J201", ParkerSkellern(j201::kSmooth));
    derivativesAreExact("Parker-Skellern general", ParkerSkellern(cardFrom(kGeneralCard)));
    derivativesAreExact("level 1", ShichmanHodges(j201::kLevel1));
    continuity();
    matchesLevel1();
    antiderivative();
    fastPath<j201::Smooth>("J201 smooth");
    fastPath<SoftKneeCard>("Z = 10");
    fastPath<j201::Measured>("J201 measured knee");
    CHECK(paramsOf<j201::Measured>().z == j201::kMeasured.z && paramsOf<j201::Smooth>().z == j201::kSmooth.z, "card types match the cards");
    CHECK(cardFrom(kJ201MCard).z == j201::kMeasured.z && cardFrom(kJ201Card).z == j201::kSmooth.z, "the C++ cards match the ngspice cards");
    realtime();
    return finish("jfet");
}
