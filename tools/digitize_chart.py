#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Digitize the J201 output-characteristics charts of the Vishay Siliconix J/SST201 datasheet (Document 70233, Rev. G)
into hardware/spice/data/j201_vishay_output.json. The datasheet itself is not in this repository:

    pdftoppm -r 600 -f 3 -l 5 -gray <datasheet.pdf> pg        # writes pg-3.pgm .. pg-5.pgm here
    python tools/digitize_chart.py --pages . --out hardware/spice/data/j201_vishay_output.json

The method:
- Each chart's grid lines were located in the 600 dpi raster (rows and columns more than 60% dark). Their pixel
  positions are below.
- Pixels map to values piecewise-linearly between grid lines, because the charts' drafting is not uniform: the
  0-0.5 V chart's last 0.05 V division is 18% narrower than the others.
- The horizontal grid lines are erased. In each column the dark runs of curve thickness (11-45 px; the grid is 4 px) are
  found, and a column is used only when it holds exactly as many runs as the chart has curves. The curves never cross,
  so they are then assigned in order. Columns crossed by labels, arrows or vertical grid lines are skipped.
- Isolated points more than a tolerance from a running median (25 points) are dropped.

Every curve was checked by overlaying the points on the raster."""
import argparse, json, os
import numpy as np

CHARTS = [   # page, grid columns (px) -> values, grid rows (px) -> values, curve count, V window, labels, unit scale
    dict(dev="VGS(off) = -0.7 V", key="low_vds", page="pg-5",
         xg=[759.5, 901.5, 1046.5, 1194.5, 1340.5, 1497.5, 1642.5, 1794.5, 1938.5, 2081.5, 2198.5],
         xv=[0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5],
         yg=[4544.5, 4675.5, 4803.5, 4929.5, 5059.5, 5187.5, 5313.5, 5439.5, 5574.5, 5697.5, 5826.5],
         yv=[300, 270, 240, 210, 180, 150, 120, 90, 60, 30, 0], n=6, xwin=[0, 0.5], tol=2.5,
         labels=["0", "-0.1", "-0.2", "-0.3", "-0.4", "-0.5"]),
    dict(dev="VGS(off) = -1.5 V", key="low_vds", page="pg-5",
         xg=[3098.5, 3239.5, 3384.5, 3533.5, 3678.5, 3835.5, 3981.5, 4132.5, 4276.5, 4420.5, 4536.5],
         xv=[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
         yg=[4544.5, 4675.5, 4803.5, 4929.5, 5059.5, 5187.5, 5313.5, 5439.5, 5574.5, 5697.5, 5826.5],
         yv=[1000, 900, 800, 700, 600, 500, 400, 300, 200, 100, 0], n=5, xwin=[0, 0.8], tol=6,
         labels=["0", "-0.3", "-0.6", "-0.9", "-1.2"],
         # past 0.82 V the VGS = 0 curve has left the chart: four curves
         extra=dict(n=4, xwin=[0.84, 1.0], labels=["-0.3", "-0.6", "-0.9", "-1.2"]),
         # the "VGS = 0 V" label sits on the VGS = 0 curve's path
         drop=[("0", 0.3, 0.5, 700, 1e9)]),
    dict(dev="VGS(off) = -0.7 V", key="to_20V", page="pg-3",
         xg=[761.5, 905.5, 1051.5, 1196.5, 1341.5, 1487.5, 1632.5, 1777.5, 1917.5, 2057.5, 2197.5],
         xv=[0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20],
         yg=[4577.5, 4705.5, 4833.5, 4961.5, 5088.5, 5216.5, 5344.5, 5471.5, 5599.5, 5727.5, 5856.5],
         yv=[400, 360, 320, 280, 240, 200, 160, 120, 80, 40, 0], n=6, xwin=[1.5, 20], tol=3,   # (the chart labels 320 "360")
         labels=["0", "-0.1", "-0.2", "-0.3", "-0.4", "-0.5"], drop=[("0", 0, 20, 372, 1e9)]),
    dict(dev="VGS(off) = -1.5 V", key="to_20V", page="pg-3",
         xg=[3096.5, 3241.5, 3386.5, 3532.5, 3677.5, 3823.5, 3968.5, 4113.5, 4254.5, 4394.5, 4534.5],
         xv=[0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20],
         yg=[4576.5, 4705.5, 4836.5, 4964.0, 5090.5, 5218.5, 5345.5, 5472.5, 5600.5, 5727.5, 5856.5],
         yv=[2000, 1800, 1600, 1400, 1200, 1000, 800, 600, 400, 200, 0], n=5, xwin=[1.5, 20], tol=12,
         labels=["0", "-0.3", "-0.6", "-0.9", "-1.2"]),
]
UA = 1e-6   # every chart's current axis here is in uA (the mA charts are entered as uA)


def runs(col, y0, gap=11):
    idx = np.where(col)[0]; out = []
    for i in idx:
        if out and i - out[-1][1] <= gap: out[-1][1] = i
        else: out.append([i, i])
    return [((r[0] + r[1]) / 2 + y0, r[1] - r[0] + 1) for r in out]


def trace(a, c, n, xwin, labels):
    xg, yg, xv, yv = c["xg"], c["yg"], c["xv"], c["yv"]
    a = a.copy()
    ytop, ybot = int(min(yg)) + 6, int(max(yg)) - 2
    for g in yg: a[int(g) - 4:int(g) + 5, :] = False
    pts = {l: [] for l in labels}
    for x in range(int(np.interp(xwin[0], xv, xg)) + 3, int(np.interp(xwin[1], xv, xg)) - 3):
        if min(abs(x - g) for g in xg) <= 6: continue
        r = [(y, l) for y, l in runs(a[ytop:ybot, x], ytop) if l >= 11]
        if len(r) != n or any(l > 45 for _, l in r): continue
        for lab, (y, _) in zip(labels, sorted(r)):
            pts[lab].append((float(np.interp(x, xg, xv)), float(np.interp(y, yg, yv))))
    return pts


def clean(c, tol):
    c = np.array(sorted(c)); keep = np.ones(len(c), bool)
    for _ in range(3):
        v = c[keep]
        med = np.array([np.median(v[max(0, i - 12):i + 13, 1]) for i in range(len(v))])
        idx = np.where(keep)[0]; keep[idx[np.abs(v[:, 1] - med) > tol]] = False
    return c[keep]


def main():
    from PIL import Image
    ap = argparse.ArgumentParser(); ap.add_argument("--pages", default="."); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = {"source": "Vishay Siliconix, J/SST201 Series datasheet, Document Number 70233, S-40393 Rev. G, 15-Mar-04: "
                     "Typical Characteristics, the four Output Characteristics charts (page 3: 0-20 V; page 5: 0-0.5 V "
                     "and 0-1 V), digitized by tools/digitize_chart.py",
           "units": {"vds": "V", "id": "A", "vgs": "V"}, "devices": {}}
    pages = {}
    for c in CHARTS:
        if c["page"] not in pages: pages[c["page"]] = np.array(Image.open(os.path.join(a.pages, c["page"] + ".pgm"))) < 128
        pts = trace(pages[c["page"]], c, c["n"], c["xwin"], c["labels"])
        if "extra" in c:
            e = c["extra"]
            for l, p in trace(pages[c["page"]], c, e["n"], e["xwin"], e["labels"]).items(): pts[l] += p
        for l, x0, x1, y0, y1 in c.get("drop", []):
            pts[l] = [p for p in pts[l] if not (x0 < p[0] < x1 and y0 < p[1] < y1)]
        curves = {}
        for l in c["labels"]:
            v = clean(pts[l], c["tol"])[::4]
            curves[l] = [[round(float(x), 4), round(float(y) * UA, 10)] for x, y in v]
        out["devices"].setdefault(c["dev"], {})[c["key"]] = curves
        print(c["dev"], c["key"], {l: len(v) for l, v in curves.items()})
    with open(a.out, "w") as f:
        json.dump(out, f, indent=0, separators=(",", ":"))


if __name__ == "__main__":
    main()
