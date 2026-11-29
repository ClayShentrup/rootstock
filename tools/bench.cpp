// rs_bench: cost per host sample of the oversampling cascades against the amps' Butter8, and of the other primitives.
// Best of several runs (the machine is shared). Prints JSON lines for tools/measure_oversampling.py.
// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp.h>

#include <chrono>
#include <cstdio>
#include <ctime>
#include <string>

#include "butter8_reference.h"

using namespace rootstock::dsp;
// this thread's CPU time (not wall time), so other processes on a shared machine do not count against us
static double cpuNs() {
#if defined(CLOCK_THREAD_CPUTIME_ID)
    timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec * 1e9 + t.tv_nsec;
#else
    return (double)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
#endif
}

template <class Fn>
static double nsPerSample(Fn&& fn, int n, int runs = 25) {
    double best = 1e300;
    for (int r = 0; r < runs; ++r) {
        const double t0 = cpuNs();
        fn(n);
        best = std::min(best, (cpuNs() - t0) / n);
    }
    return best;
}

static volatile double sink;

int main() {
    const int N = 1 << 15;   // short runs, many of them: the best one is the one the shared machine left alone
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
        // multiplies per host sample (deterministic): the half-band runs one multiply per section per low-rate sample of its stage
        auto mults = [&](const HalfbandCascade& d) { int m = 0; for (int j = 0, k = 1; (1 << j) < f; ++j, k *= 2) m += 2 * d.stage[j].n * k / 2 * 2; return m; };
        std::printf("{\"what\":\"oversampling\",\"factor\":%d,\"butter8\":%.2f,\"fast\":%.2f,\"standard\":%.2f,\"reference\":%.2f,"
                    "\"mults_butter8\":%d,\"mults_fast\":%d,\"mults_standard\":%d,\"mults_reference\":%d}\n", f,
                    bt - base, runHb(halfband::fast) - base, runHb(halfband::standard) - base, runHb(halfband::reference) - base,
                    2 * f * 4 * 5, mults(halfband::fast), mults(halfband::standard), mults(halfband::reference));
    }
    {
        Adaa1<TanhCurve> a;
        TabulatedCurve t; t.sample([](double v) { return std::tanh(v); }, 4097, -12, 12);
        TabulatedAdaa1 ta(&t);
        BlampClipper<2> b2; BlampClipper<4> b4; b2.reset(); b4.reset();
        DivergenceGuard g; g.prepare(rate, 10);
        static double in[1 << 15];
        for (int i = 0; i < N; ++i) in[i] = 4 * std::sin(0.001 * i);   // precomputed: the loop times only the processor
        auto per = [&](auto&& fn) { return nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) acc += fn(in[i]); sink = acc; }, N); };
        std::printf("{\"what\":\"nonlinear\",\"tanh\":%.2f,\"tanh_adaa\":%.2f,\"table_adaa\":%.2f,\"clip\":%.2f,\"clip_blamp2\":%.2f,\"clip_blamp4\":%.2f,\"guard\":%.2f,\"sanitize\":%.2f}\n",
                    per([](double x) { return std::tanh(x); }), per([&](double x) { return a.process(x); }),
                    per([&](double x) { return ta.process(x); }), per([](double x) { return std::clamp(x, -1.0, 1.0); }),
                    per([&](double x) { return b2.process(x); }), per([&](double x) { return b4.process(x); }),
                    per([&](double x) { return g.check(x, [] {}); }), per([](double x) { return sanitize(x); }));
    }
    {
        // the J201 drain current with gm and gds. Throughput (independent evaluations) and latency: a dependent chain,
        // each evaluation's inputs nudged by the previous result, as in a Newton solve. Four regimes.
        const ParkerSkellern ps(j201::kSmooth);
        const ShichmanHodges l1(j201::kLevel1);
        static const FastParkerSkellern<j201::Smooth> fs;
        static const FastParkerSkellern<j201::Measured> fm;
        static double vg[4096], vd[4096];
        auto fill = [&](int regime) {
            for (int i = 0; i < 4096; ++i) {
                const double p = std::sin(0.0015 * i);
                if (regime == 0) { vg[i] = -0.3 + 0.1 * p; vd[i] = 15 + 3 * p; }            // saturated
                else if (regime == 1) { vg[i] = -0.1 + 0.1 * p; vd[i] = 0.4 + 0.3 * p; }    // triode and knee
                else if (regime == 2) { vg[i] = -0.9 + 0.2 * p; vd[i] = 20; }                // subthreshold
                else { vg[i] = -1.2 + 1.4 * p; vd[i] = 6 + 5.5 * std::sin(0.0037 * i); }  // everything
            }
        };
        auto chain = [&](auto&& f) {
            return nsPerSample([&](int n) {
                double x = 0;
                for (int i = 0; i < n; ++i) { const int k = i & 4095; const JfetEval e = f(vg[k] + 1e-12 * x, vd[k] + 1e-12 * x); x = e.id + e.gm + e.gds; }
                sink = x;
            }, N, 40);
        };
        auto thru = [&](auto&& f) {
            return nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) { const JfetEval e = f(vg[i & 4095], vd[i & 4095]); acc += e.id + e.gm + e.gds; } sink = acc; }, N);
        };
        const char* names[4] = {"saturated", "knee", "subthreshold", "sweep"};
        for (int reg = 0; reg < 4; ++reg) {
            fill(reg);
            auto L = [&](double a, double b) { return l1.eval(a, b); };
            auto E = [&](double a, double b) { return ps.eval(a, b); };
            auto F = [&](double a, double b) { return fs.eval(a, b); };
            auto M = [&](double a, double b) { return fm.eval(a, b); };
            auto Z = [&](double a, double b) { return JfetEval{a, b, 0}; };
            std::printf("{\"what\":\"jfet\",\"regime\":\"%s\",\"chain_loop\":%.2f,\"chain_level1\":%.2f,\"chain_exact\":%.2f,"
                        "\"chain_fast\":%.2f,\"chain_fast_measured\":%.2f,\"thru_level1\":%.2f,\"thru_exact\":%.2f,\"thru_fast\":%.2f}\n", names[reg],
                        chain(Z), chain(L), chain(E), chain(F), chain(M), thru(L), thru(E), thru(F));
        }
        std::printf("{\"what\":\"jfet_integral\",\"smooth_sat_integral\":%.2f}\n",
                    nsPerSample([&](int n) { double acc = 0; for (int i = 0; i < n; ++i) acc += ps.saturationIntegral(vg[i & 4095]); sink = acc; }, N));
    }
    return 0;
}
