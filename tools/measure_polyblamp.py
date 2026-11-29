#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""polyBLAMP: aliasing of a hard clipper over amplitude and frequency: trivial, 2- and 4-point polyBLAMP, first-order
ADAA (for comparison), and the trivial clipper at 2x/4x/8x with half-band oversampling."""
import numpy as np
import rsm

def main():
    n = 1 << 15
    rate = 48000
    res = {}
    for f0 in (229, 1433, 3301):
        hz = f0 * rate / n
        x = rsm.periodic_sine(f0, n)
        for amp in (1.5, 4, 16):
            row = {}
            for name in ("clip", "clip-blamp2", "clip-blamp4", "clip-adaa"):
                y = rsm.process(name, x, drive=amp)
                row[name] = {"all": rsm.alias(y, f0, n), "below_f0": rsm.alias(y, f0, n, below_bin=f0)}
            for f in (2, 4, 8):
                y = rsm.process("os-clip", x, drive=amp, factor=f, design="standard", rate=rate)
                row[f"clip at {f}x"] = {"all": rsm.alias(y, f0, n), "below_f0": rsm.alias(y, f0, n, below_bin=f0)}
            key = f"{hz:.0f}Hz x{amp}"
            res[key] = row
            print(key, " ".join(f"{k}: {v['all']:.1f} ({v['below_f0']:.1f})" for k, v in row.items()))
    rsm.save("polyblamp", res)

if __name__ == "__main__":
    main()
