#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Fit the Parker-Skellern knee (Z) to the J201's own output characteristics, not to level 1.

Data: hardware/spice/data/j201_vishay_output.json, digitized from the Vishay Siliconix J/SST201 datasheet by
tools/digitize_chart.py. Two typical devices (VGS(off) = -0.7 V and -1.5 V), each with a 0-0.5 V / 0-1 V chart (the
knee) and a 0-20 V chart (saturation; points from 2 V up).

For each device and each Z on a grid, Beta and Vto are fitted by least squares; Vst = 2 kT/q, P = Q = 2, Xi = 1000,
Vbi = 0.5 and Lambda = 5 m/V (between the charts' slopes) are held. The residual is in units of the device's largest
plotted current. The knee's softness is the shape the data asks for; Beta and Vto only scale it to each device.
Writes docs/measurements/jfet_knee.json."""
import json, os, sys
import numpy as np
from scipy.optimize import least_squares

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "hardware", "spice"))
import j201_ps   # noqa: E402

ZS = [0.01, 0.03, 0.1, 0.3, 1, 2, 3, 5, 8, 10, 15, 20, 30, 50, 200]
HELD = dict(lam=0.005, vst=0.051704, xi=1000.0, vbi=0.5)


def points(dev):
    """(vgs, vds, id, chart) rows; 60 points per low-Vds curve, 20 per saturation curve from 2 V"""
    rows = []
    for key, chart in (("low_vds", 0), ("to_20V", 1)):
        for lab, c in dev[key].items():
            c = np.array(c); c = c[c[:, 0] > (0.01 if chart == 0 else 2.0)]
            idx = np.linspace(0, len(c) - 1, 60 if chart == 0 else 20).astype(int)
            rows += [(float(lab), v, i, chart) for v, i in c[idx]]
    return np.array(rows)


def fit(p, z):
    scale = p[:, 2].max()
    f = lambda x: (j201_ps.ps_ids(p[:, 0], p[:, 1], beta=x[0] * 1e-3, vto=x[1], z=z, **HELD) - p[:, 2]) / scale
    r = least_squares(f, [1.0, -0.8], bounds=([0.01, -3.0], [50.0, -0.05]))
    res = f(r.x) * 100
    return {"beta_mA_per_V2": float(r.x[0]), "vto_V": float(r.x[1]), "rms_pct": float(np.sqrt(np.mean(res ** 2))),
            "rms_low_vds_pct": float(np.sqrt(np.mean(res[p[:, 3] == 0] ** 2))),
            "rms_saturation_pct": float(np.sqrt(np.mean(res[p[:, 3] == 1] ** 2))), "max_pct": float(np.abs(res).max())}


def main():
    data = json.load(open(os.path.join(ROOT, "hardware", "spice", "data", "j201_vishay_output.json")))
    out = {"source": data["source"], "held": HELD, "profiles": {}}
    for name, dev in data["devices"].items():
        p = points(dev)
        prof = {f"{z:g}": fit(p, z) for z in ZS}
        out["profiles"][name] = prof
        best = min(prof.values(), key=lambda r: r["rms_pct"])["rms_pct"]
        print(name, " ".join(f"Z={z}: {r['rms_pct']:.3f}%" for z, r in prof.items()), f"(best {best:.3f}%)")
    # the chosen Z: the smallest grid value within 0.05 percentage points of each device's best rms
    pick = None
    for z in ZS:
        if all(prof[f"{z:g}"]["rms_pct"] - min(r["rms_pct"] for r in prof.values()) < 0.05 for prof in out["profiles"].values()):
            pick = z; break
    out["chosen_z"] = pick
    out["level1_like_z0.01_vs_chosen"] = {n: {"z0.01": prof["0.01"]["rms_pct"], f"z{pick:g}": prof[f"{pick:g}"]["rms_pct"]}
                                          for n, prof in out["profiles"].items()}
    print("chosen Z:", pick)
    os.makedirs(os.path.join(ROOT, "docs", "measurements"), exist_ok=True)
    with open(os.path.join(ROOT, "docs", "measurements", "jfet_knee.json"), "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print("wrote docs/measurements/jfet_knee.json")


if __name__ == "__main__":
    main()
