// rs_bench: cost per host sample of the oversampling cascades against the amps' Butter8, and of the other primitives.
// Best of several runs (the machine is shared). Prints JSON lines for tools/measure_oversampling.py.
// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp.h>

#include <chrono>
#include <cstdio>
#include <string>

#include "butter8_reference.h"

using namespace rootstock::dsp;
using Clock = std::chrono::steady_clock;

template <class Fn>
static double nsPerSample(Fn&& fn, int n, int runs = 7) {
    double best = 1e300;
    for (int r = 0; r < runs; ++r) {
        const auto t0 = Clock::now();
        fn(n);
        const double ns = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / n;
        best = std::min(best, ns);
    }
    return best;
}

static volatile double sink;

int main() {
    const int N = 1 << 18;
    const double rate = 48000;
    for (int f : {2, 4, 8, 16}) {
        auto runHb = [&](const HalfbandCascade& d) {
            Oversampler o; o.prepare(f, d);
            return nsPerSample([&](int n) {
                double hi[kMaxOversampling], acc = 0;
                for (int i = 0; i < n; ++i) { o.up(std::sin(0.001 * i), hi); acc += o.down(hi); }
                sink = acc;
            }, N);
        };
        baseline::Butter8Oversampler b; b.prepare(f, rate);
        const double bt = nsPerSample([&](int n) {
            double hi[kMaxOversampling], acc = 0;
            for (int i = 0; i < n; ++i) { b.up(std::sin(0.001 * i), hi); acc += b.down(hi); }
            sink = acc;
        }, N);
        // the sin() call is common to all; measure it alone and subtract
        const double base = nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) acc += std::sin(0.001 * i); sink = acc; }, N);
        std::printf("{\"what\":\"oversampling\",\"factor\":%d,\"butter8\":%.2f,\"fast\":%.2f,\"standard\":%.2f,\"reference\":%.2f}\n", f,
                    bt - base, runHb(halfband::fast) - base, runHb(halfband::standard) - base, runHb(halfband::reference) - base);
    }
    {
        Adaa1<TanhCurve> a;
        TabulatedCurve t; t.sample([](double v) { return std::tanh(v); }, 4097, -12, 12);
        TabulatedAdaa1 ta(&t);
        BlampClipper<2> b2; BlampClipper<4> b4; b2.reset(); b4.reset();
        DivergenceGuard g; g.prepare(rate, 10);
        const double base = nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) acc += 4 * std::sin(0.001 * i); sink = acc; }, N);
        auto per = [&](auto&& fn) { return nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) acc += fn(4 * std::sin(0.001 * i)); sink = acc; }, N) - base; };
        std::printf("{\"what\":\"nonlinear\",\"tanh\":%.2f,\"tanh_adaa\":%.2f,\"table_adaa\":%.2f,\"clip\":%.2f,\"clip_blamp2\":%.2f,\"clip_blamp4\":%.2f,\"guard\":%.2f,\"sanitize\":%.2f}\n",
                    per([](double x) { return std::tanh(x); }), per([&](double x) { return a.process(x); }),
                    per([&](double x) { return ta.process(x); }), per([](double x) { return std::clamp(x, -1.0, 1.0); }),
                    per([&](double x) { return b2.process(x); }), per([&](double x) { return b4.process(x); }),
                    per([&](double x) { return g.check(x, [] {}); }), per([](double x) { return sanitize(x); }));
    }
    return 0;
}
