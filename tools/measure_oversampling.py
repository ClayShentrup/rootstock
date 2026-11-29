#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Oversampling: passband ripple, stopband (what would fold onto 0-20 kHz), group delay, aliasing of an oversampled
clipper, and cost per host sample, for the half-band designs against the amps' 8th-order Butterworth (19 kHz).
Everything is measured on the C++ code: impulse responses from `rs_measure ir`, renders from `rs_measure process`,
timings from `rs_bench`."""
import json, subprocess
import numpy as np
import rsm

DESIGNS = ["fast", "standard", "reference", "butter8"]
FACTORS = [2, 4, 8, 16]
RATES = [44100.0, 48000.0]

def responses(design, factor, rate, nh=4096):
    h = rsm.run(["ir", design, factor, rate, nh])
    L = nh * factor
    up, dn = h[:L], h[L:]
    nfft = 1 << 20
    fr = np.fft.rfftfreq(nfft, 1 / (rate * factor))
    # the up path's equivalent filter carries the zero-stuffing's gain (factor); normalise it to unity at DC
    return fr, np.fft.rfft(up, nfft) / factor, np.fft.rfft(dn, nfft)

def analyse(design, factor, rate):
    fr, Hu, Hd = responses(design, factor, rate)
    pb = (fr > 0) & (fr <= 20000)
    chain = Hu * Hd
    mag = rsm.db(chain[pb])
    # what folds onto 0..20 kHz: within 20 kHz of a multiple of the host rate
    fold = np.zeros_like(fr, bool)
    for k in range(1, factor + 1):
        fold |= np.abs(fr - k * rate) <= 20000
    fold &= fr > rate / 2
    above = fr >= rate / 2 + 0.0
    ph = np.unwrap(np.angle(chain))
    w = 2 * np.pi * fr / rate
    gd = -np.gradient(ph, w)   # host samples
    def gd_at(f): return float(np.interp(f, fr, gd))
    return {
        "passband_ripple_db_0_20k": float(mag.max() - mag.min()),
        "passband_dev_db_at_18k": float(np.interp(18000, fr, rsm.db(chain))),
        "passband_dev_db_at_20k": float(np.interp(20000, fr, rsm.db(chain))),
        "up_image_rejection_db": float(-rsm.db(Hu[fold]).max()),
        "down_alias_rejection_db": float(-rsm.db(Hd[fold]).max()),
        "down_attenuation_at_nyquist_db": float(-np.interp(rate / 2, fr, rsm.db(Hd))),
        "down_attenuation_above_nyquist_plus_2k_db": float(-rsm.db(Hd[fr >= rate / 2 + 2000]).max()),
        "group_delay_samples": {str(f): gd_at(f) for f in (100, 1000, 5000, 10000, 15000, 20000)},
    }

def clip_alias(design, factor, rate):
    """a hard clipper (sine x4) and a tanh (x10) at the oversampled rate: aliases landing in 0-20 kHz"""
    n = 1 << 15
    out = {}
    for f0 in (229, 1433):   # ~300 Hz and ~2.1 kHz at 48 kHz (odd bins: no folded harmonic lands on a harmonic)
        x = rsm.periodic_sine(f0, n)
        hz = f0 * rate / n
        upto = int(20000 / rate * n)
        yc = rsm.process("os-clip", x, drive=4, factor=factor, design=design, rate=rate)
        yt = rsm.process("os-tanh", x, drive=10, factor=factor, design=design, rate=rate)
        out[f"{hz:.0f}Hz"] = {"clip_x4": rsm.alias(yc, f0, n, upto_bin=upto), "tanh_x10": rsm.alias(yt, f0, n, upto_bin=upto)}
    return out

def bench():
    r = subprocess.run(["nice", "-n", "19", rsm.exe("rs_bench")], capture_output=True, text=True, check=True)
    return [json.loads(l) for l in r.stdout.splitlines() if l.startswith("{")]

def main():
    res = {"filters": {}, "clipper_alias_db_0_20k": {}, "cost_ns_per_host_sample": None}
    for rate in RATES:
        for d in DESIGNS:
            for f in FACTORS:
                key = f"{d}/{f}x/{rate:.0f}"
                res["filters"][key] = a = analyse(d, f, rate)
                print(f"{key:>22}: ripple {a['passband_ripple_db_0_20k']:.2e} dB, at 20k {a['passband_dev_db_at_20k']:+.3f} dB, "
                      f"images -{a['up_image_rejection_db']:.1f} dB, folds onto 0-20k -{a['down_alias_rejection_db']:.1f} dB, "
                      f"gd {a['group_delay_samples']['1000']:.2f}/{a['group_delay_samples']['20000']:.2f} samples (1k/20k)")
    for d in ("standard", "butter8"):
        for f in (8, 16):
            key = f"{d}/{f}x/48000"
            res["clipper_alias_db_0_20k"][key] = c = clip_alias(d, f, 48000.0)
            print(f"{key:>22}: oversampled clipper aliases (0-20 kHz) {c}")
    res["cost_ns_per_host_sample"] = bench()
    for b in res["cost_ns_per_host_sample"]:
        print(b)
    rsm.save("oversampling", res)

if __name__ == "__main__":
    main()
