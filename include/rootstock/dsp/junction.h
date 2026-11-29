// Rootstock: a p-n junction's depletion capacitance inside a per-sample circuit solve (SPICE's diode charge), integrated by BDF2.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// A JFET's gate junctions (and any diode's) carry SPICE's depletion charge (Cjo, M, Vj, Fc):
//
//     q(v) = Cjo Vj (1 - (1 - v/Vj)^(1-M)) / (1 - M)                               v <  Fc Vj   C = Cjo (1 - v/Vj)^-M
//     q(v) = q(Fc Vj) + Cjo (F3 (v - Fc Vj) + M (v^2 - (Fc Vj)^2) / (2 Vj)) / F2     v >= Fc Vj   C = Cjo (F3 + M v / Vj) / F2
//
// with F2 = (1 - Fc)^(1+M), F3 = 1 - Fc (1 + M) (the linear extension of C past Fc Vj that keeps forward bias finite).
//
// What is here:
//   DepletionCharge<Card>   q(v) and C(v) per unit Cjo: exact, and from a table (cubic Hermite on the exact charge and
//                           capacitance, 1/16 V knots below -4 V and 1/128 V above, -40 V to Fc Vj; the exact form outside),
//                           within 1e-9 Cjo V of the exact charge, C the interpolant's own derivative so a Newton's
//                           Jacobian is consistent with the charge it integrates. No pow on the table path.
//   Bdf2Junction<Card>      the junction as a companion in a solver: i = g v + h this sample, BDF2 (Gear-2, ngspice's
//                           method=gear) about a predicted voltage, re-linearized by the caller until the solution stays
//                           within TOL_V of where the charge was linearized (Newton on the charge).
//   j201::Junctions         the J201's vendor card (Cgs0 3.002 pF, Cgd0 4.06 pF, M 0.3876, Vj 0.5 V, Fc 0.5).
//
// Why BDF2 (docs/techniques/junction-capacitance.md): a junction behind a stiff source (a gate behind 1k: 3 ns against a
// 2.6 us sample at 384 kHz) is a pole far past Nyquist. The trapezoidal rule maps it to z ~ -1 (Nyquist ringing that decays
// over thousands of samples); backward Euler and BDF2 are L-stable (it settles in a sample). Backward Euler's in-band error is
// first order (a damping term theta/2 of the reactance: about 0.2 dB at 16 kHz on a Miller-loaded gate behind 47k); BDF2's is
// second order (theta^2/3 of the reactance, under 0.02 dB there). Real-time safe: no allocation after construction.
#pragma once
#include <algorithm>
#include <cmath>

namespace rootstock::dsp {

namespace j201 {
// the J201's gate junctions (the vendor card's, as hardware/spice/j201_ps.lib's J201X / J201MX diodes Dgs and Dgd)
struct Junctions {
    static constexpr double cgs0 = 3.002e-12, cgd0 = 4.06e-12, m = 0.3876, vj = 0.5, fc = 0.5;
};
}  // namespace j201

template <class Card>
struct DepletionCharge {
    static constexpr double M = Card::m, Vj = Card::vj, Fc = Card::fc, VF = Fc * Vj;
    static inline const double F2 = std::pow(1 - Fc, 1 + M), F3 = 1 - Fc * (1 + M), QF = Vj * (1 - std::pow(1 - Fc, 1 - M)) / (1 - M);
    // the exact charge per unit Cjo, and its capacitance c
    static double exact(double v, double& c) noexcept {
        if (v < VF) { const double u = 1 - v / Vj, p = std::pow(u, -M); c = p; return Vj * (1 - u * p) / (1 - M); }
        c = (F3 + M * v / Vj) / F2;
        return QF + (F3 * (v - VF) + M / (2 * Vj) * (v * v - VF * VF)) / F2;
    }
    static constexpr double V0 = -40, V1 = -4, H1 = 1.0 / 16, H2 = 1.0 / 128;
    static constexpr int N1 = (int)((V1 - V0) / H1 + 0.5), N2 = (int)((VF - V1) / H2 + 0.5), N = N1 + N2;
    struct Table {
        double q[N + 1], c[N + 1];
        Table() { for (int i = 0; i <= N; ++i) { const double v = i <= N1 ? V0 + i * H1 : V1 + (i - N1) * H2; q[i] = exact(v, c[i]); } }
    };
    static inline const Table tab{};
    // the tabulated charge per unit Cjo (the exact form outside V0..Fc Vj), and its capacitance c
    static double q(double v, double& c) noexcept {
        if (!(v > V0 && v < VF)) return exact(v, c);
        double x, h, ih; int i;
        if (v < V1) { x = (v - V0) * (1 / H1); i = std::min((int)x, N1 - 1); x -= i; h = H1; ih = 1 / H1; }
        else { x = (v - V1) * (1 / H2); i = std::min((int)x, N2 - 1); x -= i; i += N1; h = H2; ih = 1 / H2; }
        const double q0 = tab.q[i], q1 = tab.q[i + 1], m0 = tab.c[i] * h, m1 = tab.c[i + 1] * h, dq = q1 - q0;
        const double a2 = 3 * dq - 2 * m0 - m1, a3 = m0 + m1 - 2 * dq;
        c = (m0 + x * (2 * a2 + 3 * x * a3)) * ih;
        return q0 + x * (m0 + x * (a2 + x * a3));
    }
};

// One junction in a per-sample solve. Per sample: predict() (or at(v) at the caller's own guess), solve the circuit with the
// junction as i = g v + h, then while !near(v) at(v) and solve again; finally commit(v). The charge kept is the linearized
// charge the solved current moved (within C' TOL_V^2 / 2 of the law's), so the charge the network delivered and the charge on
// the junction agree exactly.
template <class Card>
struct Bdf2Junction {
    static constexpr double TOL_V = 1e-3;
    double c0 = 0, k = 0;                              // Cjo; the solver's rate (1 / T)
    double qa = 0, qb = 0, va = 0, vb = 0, vc = 0;     // charge at n-1, n-2; voltage at n-1, n-2, n-3
    double g = 0, h = 0, vp = 0, qp = 0, cp = 0;       // this sample's companion; where it was linearized, the charge and capacitance there
    void prepare(double cjo, double fs) { c0 = cjo; k = fs; }
    void rest(double v) { double c; qa = qb = c0 * DepletionCharge<Card>::q(v, c); va = vb = vc = v; }
    void at(double v) {
        double c; const double q = c0 * DepletionCharge<Card>::q(v, c); c *= c0;
        vp = v; qp = q; cp = c; g = 1.5 * c * k; h = (1.5 * (q - c * v) - 2 * qa + 0.5 * qb) * k;
    }
    void predict() { at(3 * va - 3 * vb + vc); }   // quadratic extrapolation of the junction voltage
    double i(double v) const { return g * v + h; }
    bool near(double v) const { return std::abs(v - vp) < TOL_V; }
    void commit(double v) { qb = qa; qa = qp + cp * (v - vp); vc = vb; vb = va; va = v; }
};

}  // namespace rootstock::dsp
