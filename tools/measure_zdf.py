#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Zero-delay feedback: the response error a one-sample loop delay causes, against the exact (delay-free) loop, over
frequency and oversampling; and the nonlinear loop's error for the one-sample delay vs one linearly-implicit step, both
against Newton to convergence."""
import numpy as np
import rsm

def tone_gain(y, w, start):
    n = np.arange(start, len(y))
    c, s = np.cos(w * n), np.sin(w * n)
    A = np.stack([c, s], 1)
    a, b = np.linalg.lstsq(A, y[start:], rcond=None)[0]
    return np.hypot(a, b)

def main():
    res = {"linear_loop_error_db": {}, "nonlinear_loop_max_error": {}}
    for os_ in (1, 2, 8):
        rate = 48000 * os_
        row = {}
        for hz in (1000, 5000, 10000, 15000, 18000, 20000):
            w = 2 * np.pi * hz / rate
            x = np.cos(w * np.arange(16384))
            gd = tone_gain(rsm.process("loop-linear-delay", x, rate=rate, fc=6000, beta=-3), w, 4096)
            gz = tone_gain(rsm.process("loop-linear-zdf", x, rate=rate, fc=6000, beta=-3), w, 4096)
            row[str(hz)] = float(20 * np.log10(gd / gz))
        res["linear_loop_error_db"][f"{os_}x"] = row
        print(f"one-sample-delay error vs ZDF, low-pass 6 kHz in a x4 loop, {os_}x:", {k: round(v, 3) for k, v in row.items()})
    for os_ in (1, 8):
        rate = 48000 * os_
        for hz in (500, 4000):
            x = 0.8 * np.sin(2 * np.pi * hz / rate * np.arange(20000 * os_))
            kw = dict(rate=rate, fc=5000, beta=-0.8, drive=4)
            yn = rsm.process("loop-newton", x, **kw)
            e = {k: float(np.abs(rsm.process(k, x, **kw) - yn)[2000 * os_:].max()) for k in ("loop-delay", "loop-li")}
            res["nonlinear_loop_max_error"][f"{os_}x {hz}Hz"] = e
            print(f"tanh loop {os_}x {hz} Hz, max error vs Newton:", e)
    rsm.save("zdf", res)

if __name__ == "__main__":
    main()
