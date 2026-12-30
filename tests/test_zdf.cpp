// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/zdf.h>

#include <limits>

#include "check.h"

using namespace rootstock::dsp;

// A trapezoidal (TPT) one-pole low-pass in Zavalishin's form: v = (u - s) g / (1 + g), y = v + s, then s <- y + v.
// So y = G u + S with the instantaneous gain G = g / (1 + g) and the state part S = s / (1 + g).
struct OnePole {
    double g = 0, s = 0;
    void set(double fc, double fs) { g = std::tan(kPi * fc / fs); }
    double G() const { return g / (1 + g); }
    double S() const { return s / (1 + g); }
    LoopEval eval(double u) const { return {G() * u + S(), G()}; }
    double commit(double u) { const double v = (u - s) * g / (1 + g), y = v + s; s = y + v; return y; }
};

// The closed loop y = LP(x + beta y). Analog: H/(1 - beta H) with H = 1/(1 + s/wc): a low-pass at wc (1 - beta).
static void linearLoopResponse() {
    const double fs = 48000, fc = 6000, beta = -3;   // closed loop: a low-pass at 4 x 6 kHz (prewarped like the stage)
    for (double hz : {1000.0, 10000.0, 18000.0}) {
        auto run = [&](int mode) {
            OnePole lp; lp.set(fc, fs);
            double yd = 0;
            const size_t N = 16384;
            std::vector<double> y(N);
            for (size_t n = 0; n < N; ++n) {
                const double x = std::cos(2 * kPi * hz / fs * (double)n);
                double out;
                if (mode == 0) { out = lp.commit(x + beta * yd); }                                 // one-sample delay
                else { out = solveLinearLoop(x, beta, lp.G(), lp.S()); lp.commit(x + beta * out); }   // zero delay
                yd = out; y[n] = out;
            }
            return std::abs(tone(y, 2 * kPi * hz / fs, 4096, N));
        };
        // the zero-delay loop is the bilinear transform of the analog loop: the stage is prewarped at fc, so evaluate the
        // analog prototype at the prewarped frequency
        const double wa = std::tan(kPi * hz / fs) / std::tan(kPi * fc / fs);
        const std::complex<double> H = 1.0 / std::complex<double>(1, wa), Hc = H / (1.0 - beta * H);
        const double ref = 20 * std::log10(std::abs(Hc)), ud = 20 * std::log10(run(0)), zd = 20 * std::log10(run(1));
        std::printf("  linear loop at %.0f Hz: exact %.3f dB, zero-delay %.3f dB, one-sample delay %.3f dB\n", hz, ref, zd, ud);
        CHECK(std::abs(zd - ref) < 1e-3, "zero-delay at %.0f Hz: %.4f vs %.4f dB", hz, zd, ref);
        if (hz > 5000) CHECK(std::abs(ud - ref) > 0.5, "the one-sample delay should be visibly wrong at %.0f Hz (%.3f dB)", hz, ud - ref);
    }
}

// A nonlinear loop: y = LP(tanh(d (x + beta y))). The linearly-implicit step against the converged Newton solve.
static void nonlinearLoop() {
    const double fs = 96000, fc = 5000, beta = -0.8, drive = 4;
    for (double hz : {500.0, 4000.0}) {
        OnePole a, b, c; a.set(fc, fs); b.set(fc, fs); c.set(fc, fs);
        double yd = 0, ya = 0, yn = 0, worstLI = 0, worstUD = 0;
        int iters = 0;
        for (int n = 0; n < 20000; ++n) {
            const double x = 0.8 * std::sin(2 * kPi * hz / fs * n);
            // the stage: tanh then the low-pass; instantaneous gain = G * drive * tanh'(drive u)
            auto evalOf = [&](const OnePole& lp) {
                return [&lp, drive](double u) {
                    const double t = std::tanh(drive * u);
                    return LoopEval{lp.G() * t + lp.S(), lp.G() * drive * (1 - t * t)};
                };
            };
            const LoopResult r = solveLoopNewton(x, beta, yn, evalOf(c), 50, 1e-14);
            iters = std::max(iters, r.iterations);
            yn = c.commit(std::tanh(drive * r.u));
            const LoopResult li = solveLoopLinearImplicit(x, beta, ya, evalOf(b));
            ya = b.commit(std::tanh(drive * li.u));
            yd = a.commit(std::tanh(drive * (x + beta * yd)));
            if (n > 2000) { worstLI = std::max(worstLI, std::abs(ya - yn)); worstUD = std::max(worstUD, std::abs(yd - yn)); }
        }
        std::printf("  tanh loop at %.0f Hz: max error vs Newton: linearly-implicit %.2e, one-sample delay %.2e (Newton <= %d iterations)\n",
                    hz, worstLI, worstUD, iters);
        CHECK(worstLI < worstUD / 5, "linearly-implicit %.3g vs one-sample delay %.3g", worstLI, worstUD);
        CHECK(iters < 50, "Newton converges (%d iterations)", iters);
    }
}

static void kMethod() {
    KMethodTable k;
    auto T = [](double u) { return std::tanh(u); };
    auto dT = [](double u) { const double t = std::tanh(u); return 1 - t * t; };
    CHECK(k.build(T, dT, -2.0, -10, 10, 4001), "negative feedback around tanh is well posed");
    double w = 0;
    for (double p = -9.9; p < 9.9; p += 0.0731) { const double y = k.y(p); w = std::max(w, std::abs(y - std::tanh(p - 2 * y))); }
    CHECK(w < 1e-4, "table solves y = tanh(p + K y): %.3g", w);
    CHECK_NEAR(k.u(1.3), 1.3 - 2 * k.y(1.3), 1e-9, "u = p + K y");
    KMethodTable bad;
    CHECK(!bad.build(T, dT, 2.0, -3, 3, 401), "positive feedback with K T' > 1 is flagged");
    // the table is a curve of p: ADAA through it
    TabulatedAdaa1 a(&k.curve());
    a.reset(0);
    double acc = 0;
    for (int n = 0; n < 100; ++n) acc += a.process(5 * std::sin(0.2 * n));
    CHECK(std::isfinite(acc), "ADAA through the K-method table");
    // a NaN p (a stuck state upstream) comes out NaN, for a divergence guard to see; huge p take the table's ends
    const double nan = std::numeric_limits<double>::quiet_NaN();
    CHECK(std::isnan(k.y(nan)) && std::isnan(k.u(nan)), "K-method table: y(NaN) and u(NaN) are NaN");
    CHECK(std::isfinite(k.y(1e300)) && std::isfinite(k.y(-1e300)) && std::isfinite(k.u(1e30)), "K-method table: huge p stay finite");
}

static void adaaLoop() {
    // K = 0: the plain ADAA mean
    const LoopResult r0 = solveAdaaLoop(0.7, 0.0, 0.2, TanhCurve{});
    CHECK_NEAR(r0.y, (TanhCurve::F(0.7) - TanhCurve::F(0.2)) / 0.5, 1e-12, "K = 0 is ADAA");
    // K != 0: u = p + K mean(uPrev, u), solved
    double w = 0;
    for (double p = -4; p < 4; p += 0.37) for (double up : {-2.0, 0.0, 0.5}) {
        const LoopResult r = solveAdaaLoop(p, -1.5, up, TanhCurve{});
        const double m = std::abs(r.u - up) > 1e-9 ? (TanhCurve::F(r.u) - TanhCurve::F(up)) / (r.u - up) : std::tanh(r.u);
        w = std::max(w, std::abs(r.u - (p - 1.5 * m)));
        CHECK(r.converged, "converged at p %.2f", p);
    }
    CHECK(w < 1e-10, "ADAA loop residual %.3g", w);
    // a tabulated curve works the same way
    TabulatedCurve t; t.sample([](double x) { return std::tanh(x); }, 2001, -8, 8, TabulatedCurve::Ends::Hold);
    const LoopResult rt = solveAdaaLoop(1.0, -1.5, 0.3, t);
    CHECK(rt.converged && std::abs(rt.u - (1.0 - 1.5 * t.mean(0.3, rt.u))) < 1e-10, "tabulated ADAA loop");
}

static void noAllocation() {
    OnePole lp; lp.set(1000, 48000);
    AllocScope a;
    double y = 0;
    for (int n = 0; n < 1000; ++n) {
        const auto r = solveLoopLinearImplicit(std::sin(0.01 * n), -0.5, y, [&](double u) { return lp.eval(u); });
        y = lp.commit(r.u);
        y += solveAdaaLoop(std::sin(0.01 * n), -0.5, 0.1, TanhCurve{}).y * 0;
    }
    CHECK(a.count() == 0 && std::isfinite(y), "process allocated %ld times", a.count());
}

int main() {
    linearLoopResponse();
    nonlinearLoop();
    kMethod();
    adaaLoop();
    noAllocation();
    return finish("zdf");
}
