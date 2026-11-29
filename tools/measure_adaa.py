#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""ADAA: aliasing of tanh and a hard clip at the host rate and at 2x, trivial vs first-order ADAA (closed form and a
4097-point table), over drive and frequency; plus ADAA's own cost on the signal: the half-sample delay and its sinc droop."""
import numpy as np
import rsm

def main():
    n = 1 << 15
    rate = 48000
    res = {"alias_db": {}, "alias_below_f0_db": {}, "droop_db": {}}
    for f0 in (229, 1433, 3301):   # ~335 Hz, 2.1 kHz, 4.8 kHz
        hz = f0 * rate / n
        x = rsm.periodic_sine(f0, n)
        for drive in (3, 10, 30):
            row, lo = {}, {}
            for name in ("tanh", "tanh-adaa", "tanh-table-adaa"):
                y = rsm.process(name, x, drive=drive)
                row[name], lo[name] = rsm.alias(y, f0, n), rsm.alias(y, f0, n, below_bin=f0)
            for name in ("clip", "clip-adaa"):
                y = rsm.process(name, x, drive=drive / 3)
                row[name + f" (x{drive / 3:.0f})"], lo[name + f" (x{drive / 3:.0f})"] = rsm.alias(y, f0, n), rsm.alias(y, f0, n, below_bin=f0)
            key = f"{hz:.0f}Hz drive {drive}"
            res["alias_db"][key], res["alias_below_f0_db"][key] = row, lo
            print(key, {k: round(v, 1) for k, v in row.items()}, "below f0:", {k: round(v, 1) for k, v in lo.items()})
    # small-signal: ADAA of a nearly linear tanh is a 2-tap average (box): -20 log10 |cos(w/2)|
    for hz in (1000, 5000, 10000, 15000, 20000):
        f0 = int(round(hz / rate * n)) | 1
        y = rsm.process("tanh-adaa", rsm.periodic_sine(f0, n, amp=1e-3))
        Y = np.fft.rfft(y[4096:4096 + n]); g = 2 * np.abs(Y[f0]) / n / 1e-3
        res["droop_db"][str(hz)] = float(20 * np.log10(g))
    print("ADAA droop (dB):", res["droop_db"])
    rsm.save("adaa", res)

if __name__ == "__main__":
    main()
