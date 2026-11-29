// Minimal test harness for Rootstock's unit tests (no dependencies, runs under node for the Emscripten build).
// SPDX-License-Identifier: AGPL-3.0-or-later
#pragma once
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <vector>

namespace check {
inline int& failures() { static int f = 0; return f; }
inline int& passes() { static int p = 0; return p; }
inline long& allocations() { static long a = 0; return a; }
inline bool& counting() { static bool c = false; return c; }
}  // namespace check

#define CHECK(cond, ...)                                                                   \
    do {                                                                                   \
        if (cond) { ++check::passes(); }                                                   \
        else {                                                                             \
            ++check::failures();                                                           \
            std::printf("FAIL %s:%d: %s -- ", __FILE__, __LINE__, #cond);                  \
            std::printf(__VA_ARGS__);                                                      \
            std::printf("\n");                                                             \
        }                                                                                  \
    } while (0)

#define CHECK_NEAR(a, b, tol, what)                                                                     \
    do {                                                                                                \
        const double ca_ = (a), cb_ = (b);                                                              \
        CHECK(std::abs(ca_ - cb_) <= (tol), "%s: %.12g vs %.12g (tol %.3g)", what, ca_, cb_, (double)(tol)); \
    } while (0)

inline int finish(const char* name) {
    std::printf("%s: %d passed, %d failed\n", name, check::passes(), check::failures());
    return check::failures() ? 1 : 0;
}

// count heap allocations while a scope is active (proves the process paths are allocation-free)
struct AllocScope {
    long start;
    AllocScope() : start(check::allocations()) { check::counting() = true; }
    ~AllocScope() { check::counting() = false; }
    long count() const { return check::allocations() - start; }
};

// ---- signal helpers
constexpr double kPi = 3.14159265358979323846;

// in-place radix-2 FFT
inline void fft(std::vector<std::complex<double>>& a) {
    const size_t n = a.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[i], a[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        const std::complex<double> wl = std::polar(1.0, -2 * kPi / (double)len);
        for (size_t i = 0; i < n; i += len) {
            std::complex<double> w = 1;
            for (size_t k = 0; k < len / 2; ++k) {
                const auto u = a[i + k], v = a[i + k + len / 2] * w;
                a[i + k] = u + v; a[i + k + len / 2] = u - v; w *= wl;
            }
        }
    }
}

// Aliasing of a periodic signal whose fundamental sits exactly on FFT bin f0 (length a power of two, rectangular window):
// the power outside the harmonic bins below Nyquist, relative to the total, in dB.
// below: count only aliases under that bin (0 = all of them up to Nyquist)
inline double aliasingDb(const std::vector<double>& y, size_t f0, size_t below = 0) {
    std::vector<std::complex<double>> a(y.begin(), y.end());
    fft(a);
    double tot = 0, al = 0;
    for (size_t k = 1; k < a.size() / 2; ++k) {
        const double p = std::norm(a[k]);
        tot += p;
        if (k % f0 != 0 && (below == 0 || k < below)) al += p;
    }
    return 10 * std::log10(al / tot + 1e-300);
}

// least-squares amplitude and phase of a sinusoid at w (rad/sample) in y[from, to)
inline std::complex<double> tone(const std::vector<double>& y, double w, size_t from, size_t to) {
    double scc = 0, sss = 0, scs = 0, syc = 0, sys = 0;
    for (size_t i = from; i < to; ++i) {
        const double c = std::cos(w * (double)i), s = std::sin(w * (double)i);
        scc += c * c; sss += s * s; scs += c * s; syc += y[i] * c; sys += y[i] * s;
    }
    const double det = scc * sss - scs * scs;
    const double a = (syc * sss - sys * scs) / det, b = (sys * scc - syc * scs) / det;
    return {a, -b};   // y ~ Re{(a - jb) e^{jwn}}
}

// one translation unit per test executable: count allocations through the global operator new
void* operator new(std::size_t n) {
    if (check::counting()) ++check::allocations();
    if (void* p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void* operator new[](std::size_t n) {
    if (check::counting()) ++check::allocations();
    if (void* p = std::malloc(n ? n : 1)) return p;
    throw std::bad_alloc();
}
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
