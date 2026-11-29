#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Knob laws: the smooth audio taper against the two-segment approximation it replaces (values at every knob number,
the level change per quarter of travel, the worst slope jump), and the glide's step response and rebuild cadence."""
import numpy as np
import rsm

def two_segment(x):   # the classic 10%-at-half audio-taper approximation: two straight lines
    return np.where(x <= 0.5, 0.2 * x, 0.1 + 1.8 * (x - 0.5))

def main():
    n = 1000
    v = rsm.run(["taper", 0.5, 0.1, n]); y, s = v[:n + 1], v[n + 1:]
    x = np.linspace(0, 1, n + 1)
    y2 = two_segment(x)
    def slope_jump(yy):
        d = np.diff(yy) / np.diff(x)
        return float(np.max(d[1:] / d[:-1]))
    def quarters_db(yy):   # level change per quarter of travel, as a volume pot (from 1% so the first quarter is finite)
        g = np.interp([0.01, 0.25, 0.5, 0.75, 1.0], x, yy)
        return [float(20 * np.log10(g[i + 1] / g[i])) for i in range(4)]
    res = {
        "knob_numbers": {str(k): {"smooth": float(np.interp(k / 10, x, y)), "two_segment": float(np.interp(k / 10, x, y2))} for k in range(11)},
        "worst_slope_ratio_per_0.1%_travel": {"smooth": slope_jump(y), "two_segment": slope_jump(y2)},
        "quarters_db": {"smooth": quarters_db(y), "two_segment": quarters_db(y2)},
        "per_number_db_5_to_6": {"smooth": float(20 * np.log10(np.interp(0.6, x, y) / np.interp(0.5, x, y))),
                                 "two_segment": float(20 * np.log10(np.interp(0.6, x, y2) / np.interp(0.5, x, y2))),
                                 "4_to_5_smooth": float(20 * np.log10(np.interp(0.5, x, y) / np.interp(0.4, x, y))),
                                 "4_to_5_two_segment": float(20 * np.log10(np.interp(0.5, x, y2) / np.interp(0.4, x, y2)))},
    }
    for mode in ("onepole", "linear"):
        g = rsm.run(["glide", mode, 0.01, 32, 48000, 9600]); val, reb = g[:9600], g[9600:]
        res[f"glide_{mode}"] = {"at_10ms": float(val[479]), "settled_samples": int(np.argmax(val >= 1.0)) if (val >= 1.0).any() else None,
                                "rebuilds": int(reb.sum())}
    for k, v in res.items():
        print(k, v)
    rsm.save("knobs", res)

if __name__ == "__main__":
    main()
