// rs_measure: renders through Rootstock's primitives for the Python measurement scripts (tools/measure_*.py).
// Signals go in and out as raw little-endian float64 on stdin/stdout, so every number in docs/measurements comes from
// the shipped C++ code, not from a model of it.
// SPDX-License-Identifier: AGPL-3.0-or-later
//
//   rs_measure ir <halfband:fast|standard|reference|butter8> <factor> <hostRate> <nHost>
//       -> up impulse response (nHost*factor high-rate samples), then the down path's equivalent filter (same length)
//   rs_measure process <name> key=value ...      stdin -> stdout, one host-rate sample per input sample
//       names: tanh, tanh-adaa, tanh-table-adaa, clip, clip-adaa, clip-blamp2, clip-blamp4,
//              os-clip, os-tanh (keys: factor, design=fast|standard|reference|butter8, rate),
//              loop-delay, loop-li, loop-newton, loop-linear-delay, loop-linear-zdf (keys: fc, beta, drive, rate),
//              guard-tanh (a tanh chain with a DivergenceGuard; NaNs in the input trip it)
//   rs_measure taper <xm> <ym> <n>               -> n+1 values then n+1 slopes of AudioTaper(xm, ym) over [0, 1]
//   rs_measure glide <onepole|linear> <seconds> <cadence> <rate> <n>  -> n values of a 0 -> 1 move, then n rebuild flags
//   rs_measure jfet <smooth|fast|measured|measured-fast|level1>  stdin (vgs, vds) pairs -> stdout (id, gm, gds) triples, the J201 cards
//   rs_measure process jfet-cs model=smooth|fast|measured|measured-fast|level1 vdd= rd= rs= bypass=0|1 [z= vst=: override the smooth card's]
//       a J201 common-source stage, solved exactly each sample (memoryless: bypassed = source held at its quiescent
//       voltage); stdin = the gate voltage (biased at 0 V), stdout = the drain voltage
#include <rootstock/dsp.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "butter8_reference.h"

using namespace rootstock::dsp;

static std::vector<double> readAll() {
    std::vector<double> x;
    double buf[4096];
    size_t n;
    while ((n = std::fread(buf, sizeof(double), 4096, stdin)) > 0) x.insert(x.end(), buf, buf + n);
    return x;
}
static void writeAll(const std::vector<double>& y) { std::fwrite(y.data(), sizeof(double), y.size(), stdout); }

static const HalfbandCascade& designNamed(const std::string& n) {
    if (n == "fast") return halfband::fast;
    if (n == "reference") return halfband::reference;
    return halfband::standard;
}

struct AnyOversampler {
    bool butter = false;
    Oversampler hb;
    baseline::Butter8Oversampler b8;
    int f = 1;
    void prepare(const std::string& design, int factor, double rate) {
        butter = design == "butter8";
        f = supportedFactor(factor);
        if (butter) b8.prepare(f, rate); else hb.prepare(f, designNamed(design));
    }
    void up(double x, double* o) { if (butter) b8.up(x, o); else hb.up(x, o); }
    double down(const double* i) { return butter ? b8.down(i) : hb.down(i); }
};

static int cmdIr(int argc, char** argv) {
    if (argc < 6) return 2;
    const std::string design = argv[2];
    const int f = supportedFactor(std::atoi(argv[3]));
    const double rate = std::atof(argv[4]);
    const int nh = std::atoi(argv[5]);
    const size_t L = (size_t)nh * (size_t)f;
    std::vector<double> up(L), dn(L, 0.0);
    double hi[kMaxOversampling];
    {
        AnyOversampler o; o.prepare(design, f, rate);
        for (int n = 0; n < nh; ++n) { o.up(n == 0 ? 1.0 : 0.0, hi); for (int k = 0; k < f; ++k) up[(size_t)n * (size_t)f + (size_t)k] = hi[k]; }
    }
    // the decimator is periodically time-varying in general; for a filter-then-keep-one structure (both of ours) an
    // impulse at high-rate phase p gives y[n] = h[n f - p], so the f phases interleave into the equivalent filter h
    for (int p = 0; p < f; ++p) {
        AnyOversampler o; o.prepare(design, f, rate);
        for (int n = 0; n < nh; ++n) {
            for (int k = 0; k < f; ++k) hi[k] = (n == 0 && k == p) ? 1.0 : 0.0;
            const double y = o.down(hi);
            const long m = (long)n * f - p;
            if (m >= 0 && (size_t)m < L) dn[(size_t)m] = y;
        }
    }
    writeAll(up);
    writeAll(dn);
    return 0;
}

// the J201 common-source stage: drain voltage for gate voltage vg, solved to rounding (Newton inside a bisection bracket)
template <class Jfet>
struct CsStage {
    const Jfet& j; double vdd, rd, rs; bool bypass; double vs0 = 0;
    CsStage(const Jfet& d, double vdd_, double rd_, double rs_, bool byp) : j(d), vdd(vdd_), rd(rd_), rs(rs_), bypass(byp) {
        vs0 = solveUnbypassed(0.0).second;   // the quiescent source voltage (the bypass capacitor holds it)
    }
    template <class F> static double root(F f, double lo, double hi) {   // f increasing, f(lo) <= 0 <= f(hi)
        double x = 0.5 * (lo + hi);
        for (int it = 0; it < 200; ++it) {
            double d; const double v = f(x, d);
            if (v > 0) hi = x; else lo = x;
            double xn = x - v / d;
            if (!(xn > lo && xn < hi)) xn = 0.5 * (lo + hi);
            if (std::abs(xn - x) <= 1e-15 * (1 + std::abs(x)) || hi - lo <= 1e-15 * (1 + std::abs(x))) return xn;
            x = xn;
        }
        return x;
    }
    std::pair<double, double> solveUnbypassed(double vg) const {   // (vd, vs): vs / Rs = Id(vg - vs, vd - vs), vd = Vdd - Rd vs / Rs
        const double k = rd / rs + 1;
        const double vs = root([&](double s, double& d) {
            const JfetEval e = j.eval(vg - s, vdd - k * s);
            d = 1 / rs + e.gm + e.gds * k;
            return s / rs - e.id;
        }, 0.0, vdd / k);
        return {vdd - rd * vs / rs, vs};
    }
    double operator()(double vg) const {
        if (!bypass) return solveUnbypassed(vg).first;
        // Id(vg - vs0, vd - vs0) - (Vdd - vd) / Rd, increasing in vd
        return root([&](double vd, double& d) {
            const JfetEval e = j.eval(vg - vs0, vd - vs0);
            d = 1 / rd + e.gds;
            return e.id - (vdd - vd) / rd;
        }, vs0, vdd);
    }
};

static int cmdJfet(int argc, char** argv) {
    if (argc < 3) return 2;
    const std::string m = argv[2];
    const ParkerSkellern ps(j201::kSmooth);
    const ShichmanHodges l1(j201::kLevel1);
    const ParkerSkellern pm(j201::kMeasured);
    static const FastParkerSkellern<j201::Smooth> fs;
    static const FastParkerSkellern<j201::Measured> fm;
    const std::vector<double> x = readAll();
    std::vector<double> y;
    for (size_t i = 0; i + 1 < x.size(); i += 2) {
        const double g = x[i], d = x[i + 1];
        const JfetEval e = m == "smooth" ? ps.eval(g, d) : m == "fast" ? fs.eval(g, d) : m == "measured" ? pm.eval(g, d)
                         : m == "measured-fast" ? fm.eval(g, d) : l1.eval(g, d);
        y.insert(y.end(), {e.id, e.gm, e.gds});
    }
    writeAll(y);
    return 0;
}

static int cmdProcess(int argc, char** argv) {
    if (argc < 3) return 2;
    const std::string name = argv[2];
    std::map<std::string, std::string> kv;
    for (int i = 3; i < argc; ++i) { const char* e = std::strchr(argv[i], '='); if (e) kv[std::string(argv[i], (size_t)(e - argv[i]))] = e + 1; }
    auto num = [&](const char* k, double d) { auto it = kv.find(k); return it == kv.end() ? d : std::atof(it->second.c_str()); };
    auto str = [&](const char* k, const char* d) { auto it = kv.find(k); return it == kv.end() ? std::string(d) : it->second; };
    const double drive = num("drive", 1), rate = num("rate", 48000);
    std::vector<double> x = readAll(), y(x.size());

    if (name == "tanh") { for (size_t i = 0; i < x.size(); ++i) y[i] = std::tanh(drive * x[i]); }
    else if (name == "tanh-adaa") { Adaa1<TanhCurve> a; for (size_t i = 0; i < x.size(); ++i) y[i] = a.process(drive * x[i]); }
    else if (name == "tanh-table-adaa") {
        TabulatedCurve t; t.sample([](double v) { return std::tanh(v); }, (int)num("points", 4097), -12, 12);
        TabulatedAdaa1 a(&t);
        for (size_t i = 0; i < x.size(); ++i) y[i] = a.process(drive * x[i]);
    }
    else if (name == "clip") { for (size_t i = 0; i < x.size(); ++i) y[i] = std::clamp(drive * x[i], -1.0, 1.0); }
    else if (name == "clip-adaa") { Adaa1<HardClipCurve> a; for (size_t i = 0; i < x.size(); ++i) y[i] = a.process(drive * x[i]); }
    else if (name == "clip-blamp2" || name == "clip-blamp4") {
        // output re-aligned by the latency so it lines up with the input (the tail is padded with the last value)
        const bool four = name == "clip-blamp4";
        BlampClipper<2> b2; BlampClipper<4> b4; b2.reset(); b4.reset();
        const int L = four ? BlampClipper<4>::kLatency : BlampClipper<2>::kLatency;
        for (size_t i = 0; i < x.size() + (size_t)L; ++i) {
            const double v = drive * (i < x.size() ? x[i] : x.back());
            const double o = four ? b4.process(v) : b2.process(v);
            if (i >= (size_t)L) y[i - (size_t)L] = o;
        }
    }
    else if (name == "os-clip" || name == "os-tanh") {
        AnyOversampler o; o.prepare(str("design", "standard"), (int)num("factor", 8), rate);
        const bool clip = name == "os-clip";
        double hi[kMaxOversampling];
        for (size_t i = 0; i < x.size(); ++i) {
            o.up(drive * x[i], hi);
            for (int k = 0; k < o.f; ++k) hi[k] = clip ? std::clamp(hi[k], -1.0, 1.0) : std::tanh(hi[k]);
            y[i] = o.down(hi);
        }
    }
    else if (name.rfind("loop-", 0) == 0) {
        // y = LP(f(x + beta y)) with a TPT one-pole at fc; f = tanh(drive .) or linear (drive .)
        const double fc = num("fc", 6000), beta = num("beta", -3), g = std::tan(3.14159265358979323846 * fc / rate), G = g / (1 + g);
        const bool linear = name.find("linear") != std::string::npos;
        double s = 0, yp = 0;
        auto f = [&](double u) { return linear ? drive * u : std::tanh(drive * u); };
        auto df = [&](double u) { if (linear) return drive; const double t = std::tanh(drive * u); return drive * (1 - t * t); };
        auto commit = [&](double u) { const double v = (f(u) - s) * G, out = v + s; s = out + v; return out; };
        auto eval = [&](double u) { return LoopEval{G * f(u) + s / (1 + g), G * df(u)}; };
        for (size_t i = 0; i < x.size(); ++i) {
            double out;
            if (name == "loop-delay" || name == "loop-linear-delay") out = commit(x[i] + beta * yp);
            else if (name == "loop-linear-zdf") { const double yy = solveLinearLoop(x[i], beta, G * drive, s / (1 + g)); out = commit(x[i] + beta * yy); }
            else if (name == "loop-li") { const auto r = solveLoopLinearImplicit(x[i], beta, yp, eval); out = commit(r.u); }
            else { const auto r = solveLoopNewton(x[i], beta, yp, eval, 60, 1e-14); out = commit(r.u); }
            yp = out; y[i] = out;
        }
    }
    else if (name == "guard-tanh") {
        DivergenceGuard gd; gd.prepare(rate, num("bound", 10), (int)num("hold", 64), num("fade", 0.02));
        double state = 0;
        const double a = 0.01;
        for (size_t i = 0; i < x.size(); ++i) {
            state += a * (std::tanh(drive * x[i]) - state);   // a stateful stage that a NaN would poison forever
            y[i] = gd.check(state, [&] { state = 0; });
        }
    }
    else if (name == "jfet-cs") {
        auto run = [&](const auto& dev) {
            const CsStage<std::decay_t<decltype(dev)>> st(dev, num("vdd", 30), num("rd", 39e3), num("rs", 1.2e3), num("bypass", 1) != 0);
            for (size_t i = 0; i < x.size(); ++i) y[i] = st(x[i]);
        };
        ParkerSkellernParams card = j201::kSmooth;   // optional overrides, for the knee and subthreshold studies
        card.z = num("z", card.z); card.vst = num("vst", card.vst);
        static const FastParkerSkellern<j201::Smooth> fast;
        static const FastParkerSkellern<j201::Measured> measuredFast;
        const std::string m = str("model", "smooth");
        const ParkerSkellern exact(card), measured(j201::kMeasured);
        if (m == "smooth") run(exact);
        else if (m == "fast") run(fast);
        else if (m == "measured") run(measured);
        else if (m == "measured-fast") run(measuredFast);
        else { const ShichmanHodges l1(j201::kLevel1); run(l1); }
    }
    else { std::fprintf(stderr, "unknown processor %s\n", name.c_str()); return 2; }
    writeAll(y);
    return 0;
}

static int cmdTaper(int argc, char** argv) {
    if (argc < 5) return 2;
    const AudioTaper t(std::atof(argv[2]), std::atof(argv[3]));
    const int n = std::atoi(argv[4]);
    std::vector<double> v((size_t)(2 * n + 2));
    for (int i = 0; i <= n; ++i) { v[(size_t)i] = t((double)i / n); v[(size_t)(n + 1 + i)] = t.slope((double)i / n); }
    writeAll(v);
    return 0;
}

static int cmdGlide(int argc, char** argv) {
    if (argc < 7) return 2;
    Glide g;
    g.prepare(std::atof(argv[5]), std::atof(argv[3]), std::string(argv[2]) == "linear" ? Glide::Mode::Linear : Glide::Mode::OnePole, std::atoi(argv[4]));
    g.snap(0); g.rebuildDue();
    g.setTarget(1);
    const int n = std::atoi(argv[6]);
    std::vector<double> v((size_t)(2 * n));
    for (int i = 0; i < n; ++i) { v[(size_t)i] = g.tick(); v[(size_t)(n + i)] = g.rebuildDue() ? 1 : 0; }
    writeAll(v);
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: rs_measure ir|process|taper|glide|jfet ...\n"); return 2; }
    const std::string c = argv[1];
    if (c == "ir") return cmdIr(argc, argv);
    if (c == "process") return cmdProcess(argc, argv);
    if (c == "taper") return cmdTaper(argc, argv);
    if (c == "glide") return cmdGlide(argc, argv);
    if (c == "jfet") return cmdJfet(argc, argv);
    return 2;
}
