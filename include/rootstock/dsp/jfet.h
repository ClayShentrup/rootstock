// Rootstock: JFET drain current, smooth from cutoff through saturation (the Parker-Skellern model, ngspice NJF level 2).
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// SPICE's level-1 JFET (Shichman-Hodges) is a square law that stops dead at Vgs = Vto: the current and its slope reach
// zero together, but the curvature jumps from 2 Beta to 0. A real JFET conducts on below threshold (subthreshold
// diffusion over the channel barrier, ~60 mV/decade), so it has no such corner. Sampled, the corner sprays harmonics that
// fall only as 1/k^3 and fold back from far above any oversampled rate. See docs/techniques/smooth-jfet-cutoff.md.
//
// Parker & Skellern's model (IEEE Trans. MTT 45(9), 1997) replaces the overdrive Vgs - Vto by a softplus of it:
//
//     Vgt  = Vst ln(1 + exp((Vgs - Vto) / Vst)),          Vst = VST (1 + MVST Vds)
//     Vsat = XI (VBI - Vto) Vgt / (XI (VBI - Vto) + Vgt)
//     Vdp  = Vds (P/Q) (Vgt / (VBI - Vto))^(P - Q)
//     Vdt  = (Vsat/2) [ sqrt((Vdp sqrt(1+Z)/Vsat + 1)^2 + Z) - sqrt((Vdp sqrt(1+Z)/Vsat - 1)^2 + Z) ]
//     Id   = BETA [Vgt^Q - (Vgt - Vdt)^Q] (1 + LAMBDA |Vds|)            (Vds < 0: source and drain swap)
//
// With P = Q = 2, Vst -> 0, Z -> 0 and XI -> infinity this is exactly level 1. Far above threshold Vgt -> Vgs - Vto exponentially, so the
// level-1 voicing is kept; below it Id ~ Beta Vst^2 exp(2 (Vgs - Vto) / Vst), i.e. a subthreshold slope n kT/q = Vst/2.
// It is the EKV interpolation ln^2(1 + e^(x/2)) of MOS compact modelling, here on the JFET's own threshold.
//
// What is here:
//   ParkerSkellern   the DC drain current and its exact partial derivatives (gm = dId/dVgs, gds = dId/dVds), for
//                    Newton solvers; the saturation asymptote Beta Vgt^2 and its exact antiderivative (for ADAA);
//                    the gate voltage for a given saturation current. Matches ngspice's level-2 device to rounding.
//   ShichmanHodges   the level-1 square law with the same interface, for A/B and for the tests
//   j201::           the fitted J201 card (kSmooth) and the vendor level-1 card (kLevel1)
//
// Only the channel (drain-source current between the intrinsic nodes) is modelled. The gate junction (diffusion and
// recombination currents, depletion capacitances) is unchanged from level 1 and stays where the amps have it; the
// ngspice card in hardware/spice/j201_ps.lib keeps it identical too (subcircuit J201X).
//
// Continuity: C-infinity in Vgs everywhere and in Vds for Vds > 0 (no regions: the softplus and the smooth knee are
// analytic). At Vds = 0 the source/drain swap is C1 (value and first derivatives continuous); the second Vds-derivative
// jumps there by |4 Beta (1 - sigma((Vgs - Vto)/Vst)) - 4 Lambda gds|, as in ngspice: only the small Lambda term above threshold, and the
// amps' stages never reverse Vds anyway. Real-time safe: no allocation, no locks, no loops except a fixed-length series in
// saturationIntegral().
#pragma once
#include <cmath>

namespace rootstock::dsp {

struct JfetEval {
    double id;    // drain current, A (drain to source)
    double gm;    // dId/dVgs, S (Vds held)
    double gds;   // dId/dVds, S (Vgs held)
};

namespace jfet_detail {
// ln(1 + e^x), without overflow or cancellation
inline double softplus(double x) noexcept { return x > 0 ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }
// with its derivative 1/(1 + e^-x), from one exponential
inline void softplusAndLogistic(double x, double& sp, double& sg) noexcept {
    const double e = std::exp(-std::abs(x)), r = 1 / (1 + e);
    sp = (x > 0 ? x : 0) + std::log1p(e);
    sg = x >= 0 ? r : e * r;
}

// G(u) = integral from -inf to u of ln^2(1 + e^v) dv, exact to ~1e-15 absolute.
//   u < -1.5:  sum_{n>=2} (-1)^n 2 H_{n-1} / n^2 e^{nu}                                (t = e^u < 0.22)
//   u >= -1.5: u L^2 - 2/3 L^3 - 2 L Li2(y) - 2 Li3(y) + 2 zeta(3),  L = ln(1+e^u), y = 1/(1+e^u)
// with Li2, Li3 of y from their series in w = -ln(1 - y) = ln(1 + e^-u) <= 1.71 (Bernoulli-number coefficients;
// generated and checked by tools/jfet_spice.py --series).
inline double softplusSquaredIntegral(double u) noexcept {
    if (u < -1.5) {
        const double t = std::exp(u);
        double s = 0, tn = t, h = 0;   // h = H_{n-1}
        for (int n = 1; n <= 40; ++n) {
            if (n >= 2) s += ((n & 1) ? -2.0 : 2.0) * h / (double(n) * n) * tn;
            h += 1.0 / n;
            tn *= t;
        }
        return s;
    }
    // coefficients c_k of w^(k+1): Li2(1 - e^-w) = sum B_k/(k+1)! w^(k+1); Li3 by integrating Li2 / (e^w - 1)
    static constexpr int K = 30;
    static constexpr double li2[K] = {
        1.0, -0.25, 0.027777777777777776, 0.0, -0.0002777777777777778, 0.0, 4.72411186696901e-06, 0.0,
        -9.185773074661964e-08, 0.0, 1.8978869988971e-09, 0.0, -4.0647616451442256e-11, 0.0, 8.921691020456452e-13,
        0.0, -1.9939295860721074e-14, 0.0, 4.518980029619918e-16, 0.0, -1.0356517612181247e-17, 0.0,
        2.395218621026187e-19, 0.0, -5.581785874325009e-21, 0.0, 1.3091507554183213e-22, 0.0, -3.0874198024267403e-24,
        0.0};
    static constexpr double li3[K] = {
        1.0, -0.375, 0.0787037037037037, -0.008680555555555556, 0.00012962962962962963, 8.101851851851852e-05,
        -3.4193571608537595e-06, -1.328656462585034e-06, 8.660871756109851e-08, 2.52608759553204e-08,
        -2.144694468364065e-09, -5.140110622012979e-10, 5.24958211460083e-11, 1.0887754406636318e-11,
        -1.2779396094493695e-12, -2.369824177308745e-13, 3.104357887965462e-14, 5.261758629912506e-15,
        -7.538479549949265e-16, -1.1862322577752286e-16, 1.8316979965491384e-17, 2.706817103183735e-18,
        -4.455433897829639e-19, -6.237548492255695e-20, 1.0851521534874535e-20, 1.4491174866036082e-21,
        -2.646633975445899e-22, -3.389765348851011e-23, 6.464047733603311e-24, 7.975834489602412e-25};
    const double L = softplus(u), w = softplus(-u);
    double a = 0, b = 0;
    for (int k = K - 1; k >= 0; --k) { a = a * w + li2[k]; b = b * w + li3[k]; }
    a *= w; b *= w;
    constexpr double kZeta3 = 1.2020569031595942854;
    return u * L * L - (2.0 / 3.0) * L * L * L - 2 * L * a - 2 * b + 2 * kZeta3;
}
}  // namespace jfet_detail

// --------------------------------------------------------------------------------------------- Parker-Skellern
struct ParkerSkellernParams {   // ngspice NJF level=2 names; DC subset (no trapping, self-heating or temperature)
    double beta;     // BETA, A/V^2
    double vto;      // VTO, V (negative for an n-channel depletion JFET)
    double lambda;   // LAMBDA, 1/V
    double vst;      // VST, subthreshold potential, V (= 2 n kT/q)
    double mvst;     // MVST, 1/V
    double p, q;     // P, Q: linear- and saturated-region power laws (2, 2 = Shockley's square law)
    double z;        // Z, knee transition (0 = level 1's sharp knee)
    double xi;       // XI, saturation-knee potential factor
    double vbi;      // VBI, gate-junction potential, V
};

class ParkerSkellern {
public:
    explicit ParkerSkellern(const ParkerSkellernParams& m)
        : m_(m), k_(m.xi * (m.vbi - m.vto)), vb_(m.vbi - m.vto), c_(std::sqrt(1 + m.z)), square_(m.p == 2 && m.q == 2) {}

    const ParkerSkellernParams& params() const noexcept { return m_; }

    // drain current, any sign of Vds
    double id(double vgs, double vds) const noexcept { return eval(vgs, vds).id; }

    // drain current with gm = dId/dVgs and gds = dId/dVds
    JfetEval eval(double vgs, double vds) const noexcept {
        if (vds >= 0) return forward(vgs, vds);
        // reverse: the drain acts as the source. Id(vgs, vds) = -F(vgs - vds, -vds)
        const JfetEval f = forward(vgs - vds, -vds);
        return {-f.id, -f.gm, f.gm + f.gds};
    }

    // the effective overdrive Vgt at Vds = 0 (no MVST term): Vst ln(1 + exp((Vgs - Vto)/Vst))
    double vgt(double vgs) const noexcept { return m_.vst * jfet_detail::softplus((vgs - m_.vto) / m_.vst); }

    // the saturation asymptote Beta Vgt^Q (Vds >> Vgt, without the 1 + Lambda Vds factor). With XI large it is the
    // saturated current to within (Vgt / (XI (VBI - Vto)))^2 relative (3e-7 for the J201 card).
    double saturationCurrent(double vgs) const noexcept {
        const double g = vgt(vgs);
        return m_.beta * (square_ ? g * g : std::pow(g, m_.q));
    }

    // an antiderivative over Vgs of saturationCurrent() (Q = 2 only; MVST ignored): Beta Vst^3 G((Vgs - Vto)/Vst),
    // G(u) = integral of ln^2(1 + e^v) from -inf. Zero in deep cutoff, ~ Beta (Vgs - Vto)^3 / 3 far above threshold.
    double saturationIntegral(double vgs) const noexcept {
        const double s = m_.vst;
        return m_.beta * s * s * s * jfet_detail::softplusSquaredIntegral((vgs - m_.vto) / s);
    }

    // the largest curvature d^2/dVgs^2 of saturationCurrent() (Q = 2): 2 Beta x 1.0453..., reached 3.1 Vst above Vto. A
    // square law's is exactly 2 Beta; solvers that bound their error by the curvature (early exits) need this instead.
    static constexpr double kCurvatureFactor = 1.0453333916694745;
    double saturationCurvatureBound() const noexcept { return 2 * m_.beta * kCurvatureFactor; }

    // the gate voltage at which saturationCurrent() equals i (> 0): the inverse of Beta Vgt^Q
    double saturationVgs(double i) const noexcept {
        const double g = square_ ? std::sqrt(i / m_.beta) : std::pow(i / m_.beta, 1 / m_.q);
        const double r = g / m_.vst;   // Vgst = Vst ln(e^r - 1), without overflow
        return m_.vto + m_.vst * (r > 30 ? r + std::log1p(-std::exp(-r)) : std::log(std::expm1(r)));
    }

private:
    // Vds >= 0
    JfetEval forward(double vgs, double vds) const noexcept {
        const double vstE = m_.vst * (1 + m_.mvst * vds);
        const double x = (vgs - m_.vto) / vstE;
        double sp, sg;
        jfet_detail::softplusAndLogistic(x, sp, sg);
        const double g = vstE * sp;                                   // Vgt
        if (!(g > 0)) return {0, 0, 0};                               // deep cutoff: exp underflowed
        const double dgDvgs = sg, dgDvds = m_.vst * m_.mvst * (sp - x * sg);

        const double s = k_ * g / (k_ + g), dsDg = k_ * k_ / ((k_ + g) * (k_ + g));   // Vsat
        double vdp, dvdpDvds, dvdpDg;
        if (m_.p == m_.q) { vdp = vds; dvdpDvds = 1; dvdpDg = 0; }
        else {
            const double f = m_.p / m_.q * std::pow(g / vb_, m_.p - m_.q);
            vdp = vds * f; dvdpDvds = f; dvdpDg = (m_.p - m_.q) * vdp / g;
        }
        // Vdt = 2 u s / (A + B), u = Vdp sqrt(1+Z): the same as the paper's difference of square roots, without its
        // cancellation in saturation (u >> s) or its 0/0 when Vsat underflows
        const double c = c_, u = c * vdp;
        const double A = std::sqrt((u + s) * (u + s) + m_.z * s * s), B = std::sqrt((u - s) * (u - s) + m_.z * s * s);
        const double D = A + B;
        if (!(D > 0)) return {0, 0, 0};
        const double vdt = 2 * u * s / D;
        const double rA = 1 / A, rB = B > 0 ? 1 / B : 0;
        const double dDdu = (u + s) * rA + (u - s) * rB, dDds = ((u + s) + m_.z * s) * rA + (m_.z * s - (u - s)) * rB;
        const double dVdtDu = (2 * s - vdt * dDdu) / D, dVdtDs = (2 * u - vdt * dDds) / D;
        const double dVdtDg = dVdtDs * dsDg + dVdtDu * c * dvdpDg, dVdtDvds = dVdtDu * c * dvdpDvds;

        double i0, dI0Dg, dI0Dvdt;   // Beta [Vgt^Q - (Vgt - Vdt)^Q] and its partials
        if (square_ || m_.q == 2) {
            i0 = m_.beta * vdt * (2 * g - vdt);
            dI0Dg = 2 * m_.beta * vdt;
            dI0Dvdt = 2 * m_.beta * (g - vdt);
        } else {
            const double r = g - vdt > 0 ? g - vdt : 0, gq1 = std::pow(g, m_.q - 1), rq1 = std::pow(r, m_.q - 1);
            i0 = m_.beta * (gq1 * g - rq1 * r);
            dI0Dg = m_.beta * m_.q * (gq1 - rq1);
            dI0Dvdt = m_.beta * m_.q * rq1;
        }
        const double l = 1 + m_.lambda * vds;
        const double dI0DgTotal = dI0Dg + dI0Dvdt * dVdtDg;
        return {i0 * l, l * dI0DgTotal * dgDvgs, l * (dI0DgTotal * dgDvds + dI0Dvdt * dVdtDvds) + m_.lambda * i0};
    }

    ParkerSkellernParams m_;
    double k_, vb_, c_;
    bool square_;
};

// --------------------------------------------------------------------------------------------- level 1 (reference)
struct ShichmanHodgesParams {
    double beta, vto, lambda;
};

// SPICE level 1: Beta Vov^2 (1 + Lambda Vds) in saturation, Beta Vds (2 Vov - Vds)(1 + Lambda Vds) below, 0 at and below
// Vto. As ngspice (B = 1, no ohmic Rd/Rs), with the same reverse-mode swap as ParkerSkellern.
class ShichmanHodges {
public:
    constexpr explicit ShichmanHodges(const ShichmanHodgesParams& m) : m_(m) {}
    const ShichmanHodgesParams& params() const noexcept { return m_; }
    double id(double vgs, double vds) const noexcept { return eval(vgs, vds).id; }
    JfetEval eval(double vgs, double vds) const noexcept {
        if (vds >= 0) return forward(vgs, vds);
        const JfetEval f = forward(vgs - vds, -vds);
        return {-f.id, -f.gm, f.gm + f.gds};
    }
    double saturationCurrent(double vgs) const noexcept {
        const double v = vgs - m_.vto;
        return v > 0 ? m_.beta * v * v : 0;
    }
    double saturationIntegral(double vgs) const noexcept {
        const double v = vgs - m_.vto;
        return v > 0 ? m_.beta * v * v * v / 3 : 0;
    }

private:
    JfetEval forward(double vgs, double vds) const noexcept {
        const double vov = vgs - m_.vto;
        if (vov <= 0) return {0, 0, 0};
        const double l = 1 + m_.lambda * vds;
        if (vds >= vov) { const double q = m_.beta * vov * vov; return {q * l, 2 * m_.beta * vov * l, q * m_.lambda}; }
        const double t = m_.beta * vds * (2 * vov - vds);
        return {t * l, 2 * m_.beta * vds * l, 2 * m_.beta * (vov - vds) * l + t * m_.lambda};
    }
    ShichmanHodgesParams m_;
};

// --------------------------------------------------------------------------------------------- the J201
namespace j201 {
// Fairchild/onsemi vendor level-1 model (hardware/spice/j201.lib): Beta 1.304m, Vto -0.5961, Lambda 2.8m
inline constexpr ShichmanHodgesParams kLevel1{1.304e-3, -0.5961, 2.8e-3};
// the smooth J201 (hardware/spice/j201_ps.lib): level 1's Beta, Vto and Lambda; Vst = 2 kT/q at 300 K (n = 1, the
// ideal JFET's 60 mV/decade); Z = 0.01 (a knee 0.3% of IDSS softer than level 1's); XI 1000 and VBI = Pb = 0.5 V
inline constexpr ParkerSkellernParams kSmooth{1.304e-3, -0.5961, 2.8e-3, 0.051704, 0.0, 2.0, 2.0, 0.01, 1000.0, 0.5};

// the J201 with its measured knee (hardware/spice/j201_ps.lib, J201M / J201MX): kSmooth with Z = 8, fitted to the J201's
// own output characteristics (the Vishay Siliconix datasheet's typical curves, tools/fit_j201_knee.py), not to level 1.
// The real knee is much softer than level 1's: at Vds = Vgt the current is 92% of saturated, not 100%.
inline constexpr ParkerSkellernParams kMeasured{1.304e-3, -0.5961, 2.8e-3, 0.051704, 0.0, 2.0, 2.0, 8.0, 1000.0, 0.5};

// the same cards as types, for FastParkerSkellern<Card> (P = Q = 2 and MVST = 0 are implied)
struct Smooth {
    static constexpr double beta = 1.304e-3, vto = -0.5961, lambda = 2.8e-3, vst = 0.051704, z = 0.01, xi = 1000.0, vbi = 0.5;
};
struct Measured {
    static constexpr double beta = 1.304e-3, vto = -0.5961, lambda = 2.8e-3, vst = 0.051704, z = 8.0, xi = 1000.0, vbi = 0.5;
};
}  // namespace j201

template <class Card>
constexpr ParkerSkellernParams paramsOf() {
    return {Card::beta, Card::vto, Card::lambda, Card::vst, 0.0, 2.0, 2.0, Card::z, Card::xi, Card::vbi};
}

// --------------------------------------------------------------------------------------------- the fast path
// FastParkerSkellern<Card>: the same device, for P = Q = 2 and MVST = 0, built for a dependent Newton chain. The card
// is a type with constexpr members (j201::Smooth), so its constants fold. No exp, log1p, square root or divide is on
// the way to Id, gm and gds: two tables, built exactly in the constructor, carry them.
//
// Write the exact current as Id0 = Beta Vsat^2 h (2 rho - h), with Vgt = Vst sp(u), sp(u) = ln(1 + e^u),
// u = (Vgs - Vto)/Vst, r = Vgt / (XI (VBI - Vto)), Vsat = Vgt / (1 + r), rho = 1 + r, a = Vds / Vsat and h(a) the
// Parker-Skellern smooth minimum. Then exactly
//
//     Id0 = S(u)^2 H(h, r),    S = sqrt(Beta P) Vgt,  P = (1 + 2r)/(1 + r)^2,  H = h (1 + (1 - h)/(1 + 2r))
//
// where S^2 is the saturated current and H is exactly 0 at Vds = 0 and exactly 1 in saturation.
//
//   u table  per cell of 1/8 in u over [-40, 40], cubic Hermite coefficients of S(u) and of q(u) = 1/sp(u), from exact
//            values and slopes (so both are C1), one 64-byte line per cell. Errors under 6.4e-7 of S and q, and under
//            1.3e-7 of S for u > -1. Above u = 40 the exact forms are used (a divide; Vgs > Vto + 2 V). Below u = -40
//            (Id < 1e-40 A) S bends to zero by a C1 quadratic over 2 units of u.
//   a        1/Vsat = q/Vst + 1/(XI (VBI - Vto)) exactly, so a = Vds/Vsat is a multiply-add.
//   knee     h(a) for the card's Z: cubic Hermite on exact values and slopes, a in [0, 4] every 1/64 and every 1/4 from
//            there to kneeEnd(), where h is set to 1 with zero slope. kneeEnd() is the first knot past which 1 - h moves
//            the current by under 5e-7 (a = 5 for Z = 0.01; 46 for Z = 8, the measured knee). Past it the stage is
//            saturated and the knee isn't looked up: Id = S^2 (1 + Lambda Vds), gm = 2 S S' / Vst (1 + Lambda Vds).
//   H        r is taken from S (r = S / (sqrt(Beta) K), exact to r^3), 1/(1 + 2r) as 1 - 2r + 4r^2 (r < 1e-3).
//
// gm and gds are the exact derivatives of the function computed (the tables' own slopes), so a Newton solver sees a
// consistent Jacobian. Against ParkerSkellern (the exact model, and so ngspice) the current is within 1e-6 wherever it
// exceeds 0.1% of IDSS (tests/test_jfet.cpp). The object holds its tables (about 60 kB): construct it once (a static
// const in the kit), not per call. eval() is allocation-free.
template <class Card>
class FastParkerSkellern {
public:
    static constexpr double kBeta = Card::beta, kVto = Card::vto, kLambda = Card::lambda, kVst = Card::vst, kZ = Card::z;
    static constexpr double kInvVst = 1 / Card::vst, kK = Card::xi * (Card::vbi - Card::vto), kInvK = 1 / kK;
    static_assert(Card::z > 0, "the fast knee needs Z > 0");

    FastParkerSkellern() {
        rootBeta_ = std::sqrt(kBeta);
        invRootBetaK_ = 1 / (rootBeta_ * kK);
        // the u table: S and q with exact slopes (d/du) at each knot
        auto knot = [&](double u, double& S, double& dS, double& q, double& dq) {
            double sp, sg;
            jfet_detail::softplusAndLogistic(u, sp, sg);
            const double g = kVst * sp, dg = kVst * sg, r = g * kInvK, P = (1 + 2 * r) / ((1 + r) * (1 + r));
            const double dPdr = -2 * r / ((1 + r) * (1 + r) * (1 + r)), rootP = std::sqrt(P);
            S = rootBeta_ * rootP * g;
            dS = rootBeta_ * (rootP * dg + g * 0.5 / rootP * dPdr * dg * kInvK);
            q = 1 / sp; dq = -sg / (sp * sp);
        };
        double S0, dS0, q0, dq0;
        knot(kU0, S0, dS0, q0, dq0);
        tail_ = S0;
        for (int k = 0; k < kCells; ++k) {
            const double ua = kU0 + double(k) / kSteps, h = 1.0 / kSteps;
            double S1, dS1, q1, dq1;
            knot(ua + h, S1, dS1, q1, dq1);
            hermite(S0, dS0 * h, S1, dS1 * h, cells_[k]);
            hermite(q0, dq0 * h, q1, dq1 * h, cells_[k] + 4);
            S0 = S1; dS0 = dS1; q0 = q1; dq0 = dq1;
        }
        // the knee
        const double c = std::sqrt(1 + kZ);
        auto hk = [&](double a, double& d) {
            const double x = c * a, p = std::sqrt((x + 1) * (x + 1) + kZ), m = std::sqrt((x - 1) * (x - 1) + kZ);
            d = 0.5 * c * ((x + 1) / p - (x - 1) / m);
            return 2 * x / (p + m);   // (p - m) / 2 without cancellation
        };
        // where the knee may be called finished: e = 1 - h enters the current as about e (e + 2r), r = Vgt/K. With Vgt up
        // to 1.2 V (Vgs = Vto + 1.2 V, the gate diode then conducting milliamps) the first knot where that is under 5e-7:
        // with the u table's 2.6e-7 the fast path stays within 1e-6
        int n = 1;
        for (; n < kCoarseMax; ++n) {
            double d; const double e = 1 - hk(kA1 + double(n) / kCoarseSteps, d);
            if (e * (e + 2 * 1.2 * kInvK) < 5e-7) break;
        }
        coarseCells_ = n; a2_ = kA1 + double(n) / kCoarseSteps;
        auto kneeCell = [&](double a0, double step, double* out, bool last) {
            double d0, d1; const double y0 = hk(a0, d0); double y1 = hk(a0 + step, d1), m1 = d1 * step;
            if (last) { y1 = 1; m1 = 0; }   // h = 1, h' = 0 from kneeEnd() on: a C1 join
            hermite(y0, d0 * step, y1, m1, out);
        };
        for (int k = 0; k < kFine; ++k) kneeCell(double(k) / kFineSteps, 1 / kFineSteps, fine_[k], false);
        for (int k = 0; k < n; ++k) kneeCell(kA1 + double(k) / kCoarseSteps, 1 / kCoarseSteps, coarse_[k], k == n - 1);
    }

    double id(double vgs, double vds) const noexcept { return eval(vgs, vds).id; }

    JfetEval eval(double vgs, double vds) const noexcept {
        if (vds >= 0) return forward(vgs, vds);
        const JfetEval f = forward(vgs - vds, -vds);
        return {-f.id, -f.gm, f.gm + f.gds};
    }

    // where the knee table ends: the Vds / Vsat past which the current is within 5e-7 of saturated
    double kneeEnd() const noexcept { return a2_; }

private:
    static constexpr int kSteps = 8, kCells = 640, kFine = 256, kCoarseMax = 1024;
    static constexpr double kU0 = -40, kU1 = 40, kFineSteps = 64, kCoarseSteps = 4, kA1 = 4;

    // cubic Hermite coefficients in the cell fraction from values and (cell-scaled) slopes at both ends
    static void hermite(double y0, double m0, double y1, double m1, double* c) {
        c[0] = y0; c[1] = m0; c[2] = 3 * (y1 - y0) - 2 * m0 - m1; c[3] = 2 * (y0 - y1) + m0 + m1;
    }

    // the knee h(a) and dh/da, for a < kneeEnd()
    inline void knee(double a, double& h, double& dh) const noexcept {
        const double* c;
        double f, sc;
        if (a < kA1) { const double t = a * kFineSteps, fl = std::floor(t); f = t - fl; c = fine_[(int)fl]; sc = kFineSteps; }
        else {
            const double t = (a - kA1) * kCoarseSteps, fl = std::floor(t);
            int i = (int)fl; if (i >= coarseCells_) i = coarseCells_ - 1;
            f = t - i; c = coarse_[i]; sc = kCoarseSteps;
        }
        const double f2 = f * f;
        h = (c[0] + c[1] * f) + f2 * (c[2] + c[3] * f);
        dh = ((c[1] + 2 * c[2] * f) + 3 * c[3] * f2) * sc;
    }

    JfetEval forward(double vgs, double vds) const noexcept {
        // the cell position straight from Vgs: t = (u - U0) kSteps
        constexpr double kT = kInvVst * kSteps, kT0 = (-kVto * kInvVst - kU0) * kSteps;
        const double t = vgs * kT + kT0, l = 1 + kLambda * vds;
        double S, dS, q, dq;   // S(u), dS/du, q = 1/sp, dq/du
        if (t >= 0 && t < kCells) {
            const double fl = std::floor(t), f = t - fl, f2 = f * f;
            const double* c = cells_[(int)fl];
            S = (c[0] + c[1] * f) + f2 * (c[2] + c[3] * f); dS = ((c[1] + 2 * c[2] * f) + 3 * c[3] * f2) * kSteps;
            q = (c[4] + c[5] * f) + f2 * (c[6] + c[7] * f); dq = ((c[5] + 2 * c[6] * f) + 3 * c[7] * f2) * kSteps;
        } else if (t >= kCells) {   // u >= 40: sp = u to double precision; the exact forms
            const double u = (vgs - kVto) * kInvVst, g = kVst * u, r = g * kInvK, P = (1 + 2 * r) / ((1 + r) * (1 + r));
            const double rootP = std::sqrt(P), dPdr = -2 * r / ((1 + r) * (1 + r) * (1 + r));
            S = rootBeta_ * rootP * g; dS = rootBeta_ * kVst * (rootP + g * 0.5 / rootP * dPdr * kInvK);
            q = 1 / u; dq = -q * q;
        } else {   // u < -40 (Id < 1e-40 A): a C1 quadratic to zero over two units of u; saturated
            const double w = t * (1.0 / kSteps) + 2;
            if (w <= 0) return {0, 0, 0};
            const double s = 0.25 * tail_ * w * w, ds = 0.5 * tail_ * w, i0 = s * s;
            return {i0 * l, l * 2 * s * ds * kInvVst, kLambda * i0};
        }
        const double is = q * kInvVst + kInvK, a = vds * is;   // a = Vds / Vsat
        const double S2 = S * S;
        if (a >= a2_) return {S2 * l, l * 2 * S * dS * kInvVst, kLambda * S2};   // saturated: H = 1
        double h, dh;
        knee(a, h, dh);
        const double r = S * invRootBetaK_, w = 1 - 2 * r + 4 * r * r, wr = -2 + 8 * r, e = 1 - h;
        const double H = h * (1 + e * w), Hh = 1 + w * (e - h), Hr = h * e * wr;
        const double i0 = S2 * H;
        // d/dVgs (u' = 1/Vst): S' = dS/Vst, r' = S' invRootBetaK, h' = h'(a) Vds q'(u) / Vst^2
        const double Sv = dS * kInvVst, hv = dh * vds * dq * (kInvVst * kInvVst);
        const double dI0 = 2 * S * Sv * H + S2 * (Hh * hv + Hr * Sv * invRootBetaK_);
        return {i0 * l, l * dI0, l * S2 * Hh * dh * is + kLambda * i0};
    }

    alignas(64) double cells_[kCells][8];
    double fine_[kFine][4];
    double coarse_[kCoarseMax][4];
    double rootBeta_ = 0, invRootBetaK_ = 0, tail_ = 0, a2_ = 0;
    int coarseCells_ = 1;
};

}  // namespace rootstock::dsp
