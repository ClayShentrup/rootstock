// SPDX-License-Identifier: AGPL-3.0-or-later
#include <rootstock/dsp/knobs.h>

#include "check.h"

using namespace rootstock::dsp;

static void audioTaper() {
    const AudioTaper a(0.5, 0.1);
    CHECK_NEAR(a(0), 0, 1e-15, "A(0)");
    CHECK_NEAR(a(0.5), 0.1, 1e-12, "A(0.5) = 10%");
    CHECK_NEAR(a(1), 1, 1e-12, "A(1)");
    CHECK_NEAR(a.base(), 81, 1e-6, "10% at half travel is b = 81");
    // monotone, and no slope kink: the slope is continuous and changes by a bounded ratio between neighbours
    double prev = -1, worstRatio = 0, worstJump = 0;
    for (int i = 0; i <= 1000; ++i) {
        const double x = i / 1000.0, y = a(x);
        CHECK(y > prev, "monotone at %.3f", x);
        prev = y;
        if (i > 0) {
            const double s0 = a.slope(x - 0.001), s1 = a.slope(x);
            worstRatio = std::max(worstRatio, s1 / s0);
            const double num = (a(x) - a(x - 0.001)) / 0.001, mid = a.slope(x - 0.0005);
            worstJump = std::max(worstJump, std::abs(num - mid) / mid);
        }
    }
    CHECK(worstRatio < 1.005, "slope ratio between 0.1%% steps %.5f (the two-segment law jumps 9x)", worstRatio);
    CHECK(worstJump < 1e-5, "slope() matches the law: %.3g", worstJump);
    // another fixed point, and the mirrored law
    const AudioTaper b(0.3, 0.05);
    CHECK_NEAR(b(0.3), 0.05, 1e-12, "A(0.3) = 5%");
    CHECK_NEAR(reverseLog(a, 0.5), 0.9, 1e-12, "reverse log at half travel");
    const AudioTaper lin(0.5, 0.5);
    CHECK_NEAR(lin(0.37), 0.37, 1e-15, "ym = xm is linear");
    const AudioTaper rev(0.5, 0.8);
    CHECK_NEAR(rev(0.5), 0.8, 1e-12, "ym > xm works");
}

static void customTaper() {
    // a measured-looking law with a flat-ish start
    const double xs[5] = {0, 0.25, 0.5, 0.75, 1}, ys[5] = {0, 0.02, 0.1, 0.35, 1};
    const CustomTaper<5> t(xs, ys);
    for (int i = 0; i < 5; ++i) CHECK_NEAR(t(xs[i]), ys[i], 1e-12, "through the points");
    double prev = -1, worstKink = 0;
    for (int i = 0; i <= 4000; ++i) {
        const double x = i / 4000.0, y = t(x);
        CHECK(y >= prev, "monotone at %.4f", x);
        prev = y;
    }
    for (int i = 1; i < 4; ++i) {   // C1 at every knot: left and right slopes agree
        const double h = 1e-7, l = (t(xs[i]) - t(xs[i] - h)) / h, r = (t(xs[i] + h) - t(xs[i])) / h;
        worstKink = std::max(worstKink, std::abs(l - r) / std::max(1e-9, std::abs(l) + std::abs(r)));
    }
    CHECK(worstKink < 1e-5, "no kink at the knots: %.3g", worstKink);
    // a non-monotone-looking data set (a plateau) stays monotone
    const double ps[4] = {0, 0.4, 0.6, 1}, qs[4] = {0, 0.5, 0.5, 1};
    const CustomTaper<4> p(ps, qs);
    prev = -1;
    bool mono = true;
    for (int i = 0; i <= 1000; ++i) { const double y = p(i / 1000.0); mono = mono && y >= prev - 1e-15; prev = y; }
    CHECK(mono, "Fritsch-Carlson keeps a plateau monotone");
}

static void glide() {
    const double fs = 48000;
    Glide g; g.prepare(fs, 0.01, Glide::Mode::OnePole, 32); g.snap(0);
    CHECK(g.rebuildDue(), "a snap asks for a rebuild");
    CHECK(!g.rebuildDue(), "only once");
    g.setTarget(1);
    int rebuilds = 0, n = 0;
    double atTau = 0;
    while (g.isMoving() && n < 100000) { g.tick(); ++n; if (n == 480) atTau = g.value(); if (g.rebuildDue()) ++rebuilds; }
    CHECK_NEAR(atTau, 1 - std::exp(-1.0), 1e-3, "one-pole: 63% after one time constant");
    CHECK(g.value() == 1.0, "lands exactly on the target");
    CHECK(rebuilds >= n / 32 && rebuilds <= n / 32 + 3, "rebuilds every 32 samples while moving (%d in %d samples)", rebuilds, n);

    Glide l; l.prepare(fs, 0.03, Glide::Mode::Linear, 16); l.snap(2);
    l.setTarget(5);
    for (int i = 0; i < 720; ++i) l.tick();
    CHECK_NEAR(l.value(), 3.5, 1e-12, "linear: halfway at half the ramp");
    l.advance(720);
    CHECK(l.value() == 5.0 && !l.isMoving(), "linear: there at the end");
    l.setTarget(4);   // retarget mid-flight starts a new ramp from where it is
    l.advance(10);
    CHECK(l.value() < 5 && l.value() > 4, "retarget");
}

static void noAllocation() {
    Glide g; g.prepare(48000, 0.02);
    const AudioTaper a(0.5, 0.1);
    AllocScope s;
    double acc = 0;
    for (int i = 0; i < 1000; ++i) { if (i % 100 == 0) g.setTarget(i / 1000.0); acc += a(g.tick()); }
    CHECK(s.count() == 0 && std::isfinite(acc), "allocated %ld times", s.count());
}

int main() {
    audioTaper();
    customTaper();
    glide();
    noAllocation();
    return finish("knobs");
}
