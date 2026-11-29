#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Design the polyphase IIR half-band filters of Rootstock's oversampler and emit them as C++ constants.

The filter is the classic power-complementary elliptic half-band (Valenzuela & Constantinides 1983; the same structure as
Laurent de Soras' HIIR library, re-derived and written here from the published math):

    H(z) = 1/2 * [ A0(z^2) + z^-1 * A1(z^2) ],   Ab(z) = prod_i (a_i + z^-1) / (1 + a_i z^-1)

Each branch is a chain of first-order allpasses in z^-2, so at the low rate a section is one multiply:
y = a (x - y1) + x1. One stage changes the rate by 2; a cascade of stages gives 4x, 8x and 16x.

Design (rad/sample at the stage's HIGH rate): the passband edge wp and stopband edge ws = pi - wp are mirror images about
pi/2 (a half-band is always -3.01 dB at pi/2). With the selectivity k = tan^2(wp/2), the elliptic modulus' nome
q = exp(-pi K(k') / K(k)) gives, for an odd order N, the stopband attenuation

    A = 10 log10( (1 + k1) / k1 ),   k1 = the discrimination factor, k1^2 ~= 16 q^N  (power complementarity forces
                                      epsilon^2 = k1, so the passband deviation is ~ k1^2 / 2: negligible)

and the coefficients

    w_i = 2 q^(1/4) sum_m (-1)^m q^(m(m+1)) sin((2m+1) pi i / N)  /  (1 + 2 sum_{m>=1} (-1)^m q^(m^2) cos(2 m pi i / N))
    x_i = sqrt((1 - w_i^2 k) (1 - w_i^2 / k)) / (1 + w_i^2),        a_i = (1 - x_i) / (1 + x_i),   i = 1 .. (N-1)/2

alternating between the branches (a_1, a_3, ... in A0; a_2, a_4, ... in A1). The order is the smallest odd N whose
response, evaluated numerically on a dense grid, meets the attenuation; nothing here trusts the closed forms alone.

Cascade (our choice): stage j (j = 1 at the host rate) runs between 2^(j-1) fs and 2^j fs. It must keep the passband
(0 .. fp) and remove whatever would fold onto it: content within fp of the low rate 2^(j-1) fs. So its stopband starts at
2^(j-1) fs - fp. Normalised to its high rate: transition tw_j = (2^(j-1) fs - 2 fp) / (2^j fs). The constants are designed at
fs = 44.1 kHz, fp = 20 kHz, the worst common case; at 48 kHz and up the same normalised filters are flat further out.

Usage:
    design_halfband.py                      # print the designs and their measured responses
    design_halfband.py --emit PATH          # write the C++ header
    design_halfband.py --check PATH         # fail if PATH differs from what would be emitted (CI)
    design_halfband.py --att 100 --tw 0.05  # one custom stage
"""
import argparse
import math
import sys

import numpy as np
from scipy.special import ellipk

PRESETS = [  # name, stopband attenuation target (dB), what it is for
    ("fast", 70.0, "the cheapest design: 70 dB, for previews and very low-cost paths"),
    ("standard", 100.0, "the default: 100 dB (10 dB over the 90 dB target), flat to 20 kHz at 44.1 kHz"),
    ("reference", 130.0, "reference renders: 130 dB, below double-precision engine noise in practice"),
]
BASE_RATE = 44100.0
PASSBAND = 20000.0
MAX_STAGES = 4  # 2x, 4x, 8x, 16x
MAX_COEFS = 16


def nome(k):
    """Nome of the modulus k (scipy's ellipk takes the parameter m = k^2)."""
    return math.exp(-math.pi * ellipk(1.0 - k * k) / ellipk(k * k))


def coefficients(n_order, k, q):
    a = []
    for i in range(1, (n_order - 1) // 2 + 1):
        num = 0.0
        for m in range(0, 60):
            t = (-1) ** m * q ** (m * (m + 1)) * math.sin((2 * m + 1) * math.pi * i / n_order)
            num += t
            if abs(t) < 1e-300:
                break
        den = 0.0
        for m in range(1, 60):
            t = (-1) ** m * q ** (m * m) * math.cos(2 * m * math.pi * i / n_order)
            den += t
            if abs(t) < 1e-300:
                break
        w = 2.0 * q ** 0.25 * num / (1.0 + 2.0 * den)
        x = math.sqrt((1.0 - w * w * k) * (1.0 - w * w / k)) / (1.0 + w * w)
        a.append((1.0 - x) / (1.0 + x))
    return a


def response(a, w):
    """Complex response of H at high-rate angular frequencies w (rad/sample)."""
    z2 = np.exp(-2j * w)
    a0 = np.ones_like(w, dtype=complex)
    a1 = np.ones_like(w, dtype=complex)
    for i, c in enumerate(a):
        sec = (c + z2) / (1.0 + c * z2)
        if i % 2 == 0:
            a0 *= sec
        else:
            a1 *= sec
    return 0.5 * (a0 + np.exp(-1j * w) * a1)


def measure(a, tw, n=200001):
    wp = math.pi * (0.5 - tw)  # passband edge (rad/sample at the high rate)
    ws = math.pi - wp
    wpass = np.linspace(0, wp, n // 2)
    wstop = np.linspace(ws, math.pi, n // 2)
    hp = np.abs(response(a, wpass))
    hs = np.abs(response(a, wstop))
    ripple = 20 * np.log10(hp.max()) - 20 * np.log10(hp.min())
    att = -20 * np.log10(hs.max())
    return ripple, att


def design(att_db, tw):
    """Smallest odd order meeting att_db over a transition tw (normalised to the high rate)."""
    if not 0.0 < tw < 0.5:
        raise ValueError("transition must be in (0, 0.5)")
    k = math.tan(math.pi * (0.25 - tw / 2)) ** 2
    q = nome(k)
    # estimate from k1^2 ~ 16 q^N, A ~ -10 log10(k1), then confirm numerically
    n_order = max(3, int(math.ceil((att_db / 10.0 * math.log(10) + math.log(4)) * 2 / -math.log(q))))
    if n_order % 2 == 0:
        n_order += 1
    while n_order > 3:  # step down while a lower order still meets it
        a = coefficients(n_order - 2, k, q)
        if measure(a, tw, 20001)[1] >= att_db:
            n_order -= 2
        else:
            break
    while True:
        a = coefficients(n_order, k, q)
        ripple, att = measure(a, tw)
        if att >= att_db:
            break
        n_order += 2
    if len(a) > MAX_COEFS:
        raise ValueError(f"{len(a)} coefficients exceeds MAX_COEFS={MAX_COEFS}")
    return {"a": a, "order": n_order, "tw": tw, "k": k, "q": q, "att": att, "ripple": ripple}


def stage_transition(j, fs=BASE_RATE, fp=PASSBAND):
    lo = fs * 2 ** (j - 1)
    return (lo - 2 * fp) / (2 * lo)


def cascade(att_db, fs=BASE_RATE, fp=PASSBAND):
    return [design(att_db, stage_transition(j, fs, fp)) for j in range(1, MAX_STAGES + 1)]


def emit(presets):
    out = []
    w = out.append
    w("// GENERATED by tools/design_halfband.py -- do not edit; regenerate with")
    w("//   python3 tools/design_halfband.py --emit include/rootstock/dsp/halfband_designs.h")
    w("// SPDX-License-Identifier: AGPL-3.0-or-later")
    w("//")
    w("// Polyphase IIR half-band coefficients, one stage per factor of two. Stage j runs between 2^(j-1) fs and 2^j fs;")
    w(f"// designed at fs = {BASE_RATE:.0f} Hz with the passband to {PASSBAND:.0f} Hz, stopband from 2^(j-1) fs - {PASSBAND:.0f} Hz.")
    w("// The designs are normalised, so at higher host rates the same filters are flat further out.")
    w("#pragma once")
    w("")
    w("namespace rootstock::dsp {")
    w("")
    w(f"constexpr int kHalfbandMaxCoefs = {MAX_COEFS};")
    w(f"constexpr int kHalfbandMaxStages = {MAX_STAGES};")
    w("")
    w("struct HalfbandStage {")
    w("    int n;                       // coefficients (both branches): even indices -> branch 0, odd -> branch 1")
    w("    double transition;           // transition width over the stage's high rate (passband edge 0.25 - tw/2)")
    w("    double attenuationDb;        // measured minimum stopband attenuation of this stage")
    w("    double a[kHalfbandMaxCoefs];")
    w("};")
    w("")
    w("struct HalfbandCascade {")
    w("    const char* name;")
    w("    double targetDb;")
    w("    HalfbandStage stage[kHalfbandMaxStages];   // [0]: host rate <-> 2x, [1]: 2x <-> 4x, ...")
    w("};")
    w("")
    w("namespace halfband {")
    for name, att, desc in presets:
        st = cascade(att)
        w("")
        w(f"// {desc}")
        w(f"inline constexpr HalfbandCascade {name} = {{")
        w(f'    "{name}", {att:.1f},')
        w("    {")
        for s in st:
            coefs = ", ".join(f"{c:.17g}" for c in s["a"])
            w(f"        {{ {len(s['a'])}, {s['tw']:.17g}, {s['att']:.3f},")
            w(f"          {{ {coefs} }} }},")
        w("    }")
        w("};")
    w("")
    w("}  // namespace halfband")
    w("}  // namespace rootstock::dsp")
    w("")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--emit")
    ap.add_argument("--check")
    ap.add_argument("--att", type=float)
    ap.add_argument("--tw", type=float)
    args = ap.parse_args()
    if args.att is not None or args.tw is not None:
        d = design(args.att or 100.0, args.tw or stage_transition(1))
        print(f"order {d['order']}, {len(d['a'])} coefficients, stopband {d['att']:.2f} dB, passband ripple {d['ripple']:.3g} dB")
        print(", ".join(f"{c:.17g}" for c in d["a"]))
        return 0
    text = emit(PRESETS)
    if args.emit:
        with open(args.emit, "w") as f:
            f.write(text)
        print(f"wrote {args.emit}")
    if args.check:
        with open(args.check) as f:
            have = f.read()
        # same structure, and every number equal to 1e-12 relative (another numpy/scipy may round the last digit differently)
        import re
        num = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
        if num.sub("#", have) != num.sub("#", text):
            print(f"{args.check} is stale (structure differs): regenerate with --emit", file=sys.stderr)
            return 1
        # coefficients (17 digits) to 1e-12 relative; the 3-decimal attenuations to their last printed digit
        bad = [(a, b) for a, b in zip(num.findall(have), num.findall(text))
               if abs(float(a) - float(b)) > (1e-12 * abs(float(b)) if len(b.split(".")[-1]) > 6 else 0.0015)]
        if bad:
            print(f"{args.check} is stale ({len(bad)} numbers differ, e.g. {bad[0][0]} vs {bad[0][1]}): regenerate with --emit", file=sys.stderr)
            return 1
        print(f"{args.check} is up to date")
    if not args.emit and not args.check:
        for name, att, _ in PRESETS:
            print(f"{name} (target {att} dB)")
            for j, s in enumerate(cascade(att), 1):
                print(f"  stage {j}: tw {s['tw']:.5f}, order {s['order']}, {len(s['a'])} coefs, "
                      f"stopband {s['att']:.2f} dB, ripple {s['ripple']:.2e} dB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
