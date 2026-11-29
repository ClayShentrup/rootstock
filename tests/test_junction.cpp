// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/junction.h>

#include <algorithm>

#include "check.h"

using namespace rootstock::dsp;
using DC = DepletionCharge<j201::Junctions>;

int main() {
    {   // the table against the exact charge, and its capacitance against the exact capacitance, over -60 .. +1 V
        double wq = 0, wc = 0, cont = 0;
        for (double v = -60; v <= 1.0; v += 1.0 / 997) {
            double ce, ct; const double qe = DC::exact(v, ce), qt = DC::q(v, ct);
            wq = std::max(wq, std::abs(qe - qt)); wc = std::max(wc, std::abs(ce - ct) / ce);
        }
        // continuity of the exact form at Fc Vj (value and slope)
        double c1, c2; const double a = DC::exact(DC::VF - 1e-9, c1), b = DC::exact(DC::VF + 1e-9, c2); cont = std::abs(a - b) + std::abs(c1 - c2);
        CHECK(wq < 1.5e-9, "table charge within 1.5e-9 Cjo V: %.3g", wq);
        CHECK(wc < 1e-6, "table capacitance within 1e-6 relative: %.3g", wc);
        CHECK(cont < 1e-8, "the exact form is C1 at Fc Vj: %.3g", cont);
    }
    {   // a junction behind a stiff source settles in a sample (no Nyquist ringing): an RC with tau = T / 1000, driven by a step
        const double fs = 384000, R = 1 / (j201::Junctions::cgs0 * fs * 1000);
        Bdf2Junction<j201::Junctions> j; j.prepare(j201::Junctions::cgs0, fs); j.rest(-1);
        double worst = 0;
        for (int n = 0; n < 50; ++n) {
            const double vs = -1 + (n >= 10 ? 0.5 : 0);
            j.predict(); double v = 0;
            for (int pass = 0; pass < 8; ++pass) { v = (vs / R - j.h) / (1 / R + j.g); if (j.near(v)) break; j.at(v); }
            j.commit(v);
            if (n >= 12) worst = std::max(worst, std::abs(v - vs));
        }
        CHECK(worst < 1e-6, "a stiff junction settles within two samples of a step: %.3g V", worst);
    }
    {   // in band, BDF2 against the exact RC response: a 16 kHz sine through 47k into a 30 pF (fixed bias, small signal)
        const double fs = 384000, R = 47e3, f = 16000; Bdf2Junction<j201::Junctions> j; const double c0 = 30e-12;
        j.prepare(c0, fs); j.rest(-5);
        double c; DC::q(-5, c); const double C = c0 * c;
        std::complex<double> acc = 0, ref = 0; const int N = 384000;
        for (int n = 0; n < N; ++n) {
            const double vs = -5 + 0.01 * std::sin(2 * 3.14159265358979 * f * n / fs);
            j.predict(); double v = 0;
            for (int pass = 0; pass < 8; ++pass) { v = (vs / R - j.h) / (1 / R + j.g); if (j.near(v)) break; j.at(v); }
            j.commit(v);
            if (n >= N / 2) { const auto e = std::polar(1.0, -2 * 3.14159265358979 * f * n / fs); acc += (v + 5) * e; ref += (vs + 5) * e; }
        }
        const std::complex<double> H = acc / ref, Ha = 1.0 / std::complex<double>(1, 2 * 3.14159265358979 * f * R * C);
        CHECK(std::abs(20 * std::log10(std::abs(H) / std::abs(Ha))) < 0.02, "BDF2 in band: %.4f dB vs the exact RC at 16 kHz", 20 * std::log10(std::abs(H) / std::abs(Ha)));
    }
    return finish("junction");
}
