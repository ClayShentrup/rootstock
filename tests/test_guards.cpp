// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/guards.h>

#include <limits>

#include "check.h"

using namespace rootstock::dsp;

static void sanitizing() {
    const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
    CHECK(!isFinite(nan) && !isFinite(inf) && !isFinite(-inf) && isFinite(1e308) && isFinite(0.0), "isFinite (double)");
    CHECK(!isFinite(std::numeric_limits<float>::quiet_NaN()) && isFinite(3e38f), "isFinite (float)");
    CHECK(sanitize(nan) == 0 && sanitize(inf) == 0 && sanitize(2e6) == 1e6 && sanitize(-2e6) == -1e6 && sanitize(0.25) == 0.25, "sanitize");
    float buf[6] = {0.5f, std::numeric_limits<float>::quiet_NaN(), -std::numeric_limits<float>::infinity(), 3.0f, -9.0f, 1e-40f};
    const int bad = sanitizeBlock(buf, 6, 4.0f);
    CHECK(bad == 2 && buf[1] == 0 && buf[2] == 0 && buf[3] == 3 && buf[4] == -4, "sanitizeBlock (%d bad)", bad);
    CHECK(flushDenormal(1e-310) == 0 && flushDenormal(1e-3) == 1e-3 && flushDenormal(1e-40f) == 0, "flushDenormal");
}

static void divergence() {
    DivergenceGuard g; g.prepare(48000, 50, 16, 0.01);
    int resets = 0;
    auto reset = [&] { ++resets; };
    double w = 0;
    for (int n = 0; n < 1000; ++n) { const double y = 40 * std::sin(0.01 * n); w = std::max(w, std::abs(g.check(y, reset) - y)); }
    CHECK(resets == 0 && w == 0, "healthy signals pass untouched");
    // a NaN trips at once, mutes, then fades in monotonically over 10 ms
    CHECK(g.check(std::numeric_limits<double>::quiet_NaN(), reset) == 0 && resets == 1, "NaN resets at once");
    double prev = 0; bool mono = true; int n = 0;
    while (g.fading() && n < 2000) { const double y = g.check(1.0, reset); mono = mono && y >= prev; prev = y; ++n; }
    CHECK(mono && n >= 470 && n <= 490, "fade-in monotone over 480 samples (%d)", n);
    // brief excursions over the bound are tolerated; a sustained one resets
    for (int i = 0; i < 15; ++i) g.check(80, reset);
    g.check(0, reset);
    CHECK(resets == 1, "15 samples over the bound: no reset");
    for (int i = 0; i < 16; ++i) g.check(80, reset);
    CHECK(resets == 2 && g.resets() == 2, "16 samples over the bound: reset");
    const double ok[3] = {1, -2, 3}, blown[3] = {1, std::numeric_limits<double>::infinity(), 3};
    CHECK(!g.statesDiverged(ok, 3) && g.statesDiverged(blown, 3), "statesDiverged");
}

int main() {
    sanitizing();
    divergence();
    return finish("guards");
}
