// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/oversampling.h>

#include "check.h"

using namespace rootstock::dsp;

static const HalfbandCascade* kDesigns[] = {&halfband::fast, &halfband::standard, &halfband::reference};

// The generated constants and the run-time designer are the same math (Python/scipy vs C++/AGM): they must agree.
static void designerMatchesConstants() {
    for (const auto* d : kDesigns) {
        for (int j = 0; j < kHalfbandMaxStages; ++j) {
            const HalfbandStage& s = d->stage[j];
            const HalfbandStage r = designHalfband(d->targetDb, s.transition);
            CHECK(r.n == s.n, "%s stage %d: %d vs %d coefficients", d->name, j, r.n, s.n);
            double worst = 0;
            for (int i = 0; i < std::min(r.n, s.n); ++i) worst = std::max(worst, std::abs(r.a[i] - s.a[i]));
            CHECK(worst < 1e-12, "%s stage %d: coefficients differ by %.3g", d->name, j, worst);
            CHECK(std::abs(r.attenuationDb - s.attenuationDb) < 0.05, "%s stage %d: %.3f vs %.3f dB", d->name, j,
                  r.attenuationDb, s.attenuationDb);
            CHECK(s.attenuationDb >= d->targetDb, "%s stage %d: %.2f dB under target", d->name, j, s.attenuationDb);
        }
    }
}

static void unityAtDc() {
    for (int f : {1, 2, 4, 8, 16}) {
        Oversampler o; o.prepare(f);
        double hi[kMaxOversampling], y = 0;
        for (int n = 0; n < 4000; ++n) { o.up(1.0, hi); y = o.down(hi); }
        double worst = 0;
        for (int k = 0; k < f; ++k) worst = std::max(worst, std::abs(hi[k] - 1));
        CHECK(worst < 1e-9, "factor %d: up DC off by %.3g", f, worst);
        CHECK_NEAR(y, 1.0, 1e-9, "down DC");
    }
    CHECK(supportedFactor(3) == 4 && supportedFactor(5) == 8 && supportedFactor(12) == 16 && supportedFactor(64) == 16,
          "supportedFactor rounds up to a power of two");
}

// up -> down at host rate fs: flat to 20 kHz within 0.01 dB (44.1 and 48 kHz), and the measured phase matches the
// analytic cascade response (so cascadeGroupDelay describes the code)
static void passbandFlat() {
    for (double fs : {44100.0, 48000.0}) {
        for (int f : {2, 4, 8, 16}) {
            for (double hz : {100.0, 1000.0, 10000.0, 18000.0, 20000.0}) {
                Oversampler o; o.prepare(f);
                const double w = 2 * kPi * hz / fs;
                const size_t N = 16384;
                std::vector<double> y(N);
                double hi[kMaxOversampling];
                for (size_t n = 0; n < N; ++n) { o.up(std::cos(w * (double)n), hi); y[n] = o.down(hi); }
                const auto t = tone(y, w, 4096, N);
                const double db = 20 * std::log10(std::abs(t));
                CHECK(std::abs(db) < 0.01, "fs %.0f factor %d at %.0f Hz: %.4f dB", fs, f, hz, db);
                const auto h = cascadeResponse(halfband::standard, f, hz, fs);
                const auto expect = h * h;   // up and down are the same filter
                const double dphi = std::arg(t / expect);
                CHECK(std::abs(dphi) < 1e-3, "fs %.0f factor %d at %.0f Hz: phase off by %.3g rad", fs, f, hz, dphi);
            }
        }
    }
}

// the decimator: a high-rate tone that would fold onto the audio band comes out at least the design's attenuation down
static void decimatorRejects() {
    const double fs = 44100;
    for (int f : {2, 4, 8, 16}) {
        for (double target : {1000.0, 7000.0, 19900.0}) {
            for (int img = 1; img <= f / 2; ++img) for (double sg : {-1.0, 1.0}) {
                const double hz = img * fs + sg * target;   // folds onto `target`
                if (hz >= fs * f / 2) continue;
                Downsampler d; d.prepare(f);
                const double w = 2 * kPi * hz / (fs * f);
                const size_t N = 8192;
                std::vector<double> y(N);
                double hi[kMaxOversampling];
                for (size_t n = 0; n < N; ++n) {
                    for (int k = 0; k < f; ++k) hi[k] = std::cos(w * (double)(n * f + k));
                    y[n] = d.process(hi);
                }
                const double alias = 20 * std::log10(std::abs(tone(y, 2 * kPi * target / fs, 2048, N)) + 1e-300);
                CHECK(alias < -100, "factor %d: %.0f Hz folds onto %.0f Hz at %.1f dB", f, hz, target, alias);
            }
        }
    }
}

// the upsampler: images of a host-rate tone at k fs +/- f are at least the design's attenuation down
static void upsamplerRejectsImages() {
    const double fs = 48000;
    for (int f : {2, 4, 8, 16}) {
        for (double hz : {1000.0, 12000.0, 20000.0}) {
            Upsampler u; u.prepare(f);
            const size_t N = 4096;
            std::vector<double> y(N * (size_t)f);
            double hi[kMaxOversampling];
            for (size_t n = 0; n < N; ++n) {
                u.process(std::cos(2 * kPi * hz / fs * (double)n), hi);
                for (int k = 0; k < f; ++k) y[n * (size_t)f + (size_t)k] = hi[k];
            }
            double worst = -400;
            for (int img = 1; img < f; ++img)
                for (double s : {-1.0, 1.0}) {
                    const double fi = img * fs + s * hz;
                    if (fi <= 0 || fi >= fs * f / 2) continue;
                    worst = std::max(worst, 20 * std::log10(std::abs(tone(y, 2 * kPi * fi / (fs * f), 1024 * (size_t)f, y.size())) + 1e-300));
                }
            CHECK(worst < -100, "factor %d at %.0f Hz: worst image %.1f dB", f, hz, worst);
        }
    }
}

static void groupDelaySane() {
    // the group delay is positive, finite and a few host samples at most in the passband
    for (int f : {2, 4, 8, 16}) {
        for (double hz : {100.0, 5000.0, 15000.0}) {
            const double gd = cascadeGroupDelay(halfband::standard, f, hz, 48000);
            CHECK(gd > 0 && gd < 20, "factor %d at %.0f Hz: group delay %.3f samples", f, hz, gd);
        }
    }
}

static void runtimeCascade() {
    // a 32 kHz host: the passband is capped below its Nyquist; the cascade still meets the attenuation and is flat to 14 kHz
    const auto c = designHalfbandCascade(32000, 14000, 100);
    for (int j = 0; j < kHalfbandMaxStages; ++j) CHECK(c.stage[j].attenuationDb >= 100, "32k stage %d: %.1f dB", j, c.stage[j].attenuationDb);
    const double db = 20 * std::log10(std::abs(cascadeResponse(c, 8, 14000, 32000)));
    CHECK(std::abs(db) < 0.001, "32k cascade at 14 kHz: %.4f dB", db);
}

static void noAllocation() {
    Oversampler o; o.prepare(8);
    double hi[kMaxOversampling];
    AllocScope a;
    double acc = 0;
    for (int n = 0; n < 1000; ++n) { o.up(std::sin(n * 0.1), hi); acc += o.down(hi); }
    CHECK(a.count() == 0, "process allocated %ld times", a.count());
    CHECK(std::isfinite(acc), "finite");
}

int main() {
    designerMatchesConstants();
    unityAtDc();
    passbandFlat();
    decimatorRejects();
    upsamplerRejectsImages();
    groupDelaySane();
    runtimeCascade();
    noAllocation();
    return finish("oversampling");
}
