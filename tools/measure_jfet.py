#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""The smooth-cutoff J201 (rootstock/dsp/jfet.h, j201::kSmooth) against the level-1 J201 it replaces (j201::kLevel1):

  fit        the DC error above threshold (transfer, gm, output characteristics), the datasheet figures, and three of
             Hanwell's common-source stages (bias point and transfer curve)
  spice      the C++ against ngspice's own NJF level=2 device (the sweeps committed in tests/data/jfet_ngspice.h)
  aliasing   one J201 common-source stage driven into cutoff by a 2637 Hz tone, sampled at 384 kHz (48 kHz x 8):
             the energy folded below the fundamental, level 1 against the smooth model (and level 1 at 768 kHz)
  fast path  FastParkerSkellern against the exact model: current, stages, aliasing
  knee       the measured knee (j201::kMeasured) against the smooth card and level 1: shape, stages, aliasing
  cost       ns per drain-current evaluation (rs_bench): level 1, the exact model and the fast path, in a dependent chain
             and in throughput, by regime

Every number comes from the compiled C++ (rs_measure, rs_bench)."""
import json, os, re, subprocess
import numpy as np
import rsm

BETA, VTO, LAM = 1.304e-3, -0.5961, 2.8e-3
IDSS10 = BETA * VTO ** 2 * (1 + LAM * 10)
STAGES = {   # Hanwell's J201 stages at its 30 V preamp rail
    "V1 (Rd 39k, Rs 1.2k bypassed)": dict(rd=39e3, rs=1.2e3, bypass=1),
    "cold clipper (Rd 68k, Rs 4.7k)": dict(rd=68e3, rs=4.7e3, bypass=0),
    "V2a (Rd 100k, Rs 2.2k)": dict(rd=100e3, rs=2.2e3, bypass=0),
}


def jfet(model, vgs, vds):
    vgs, vds = np.broadcast_arrays(np.asarray(vgs, float), np.asarray(vds, float))
    x = np.stack([vgs.ravel(), vds.ravel()], 1).ravel()
    r = rsm.run(["jfet", model], x).reshape(-1, 3)
    return r[:, 0].reshape(vgs.shape), r[:, 1].reshape(vgs.shape), r[:, 2].reshape(vgs.shape)


def stage(model, vin, **kw):
    return rsm.process("jfet-cs", vin, model=model, vdd=30, **kw)


def fit():
    out = {}
    vg = np.linspace(-1.5, 0.3, 18001)
    # saturated transfer (Vds 10 V) and gm
    a, ga, _ = jfet("smooth", vg, 10.0); b, gb, _ = jfet("level1", vg, 10.0)
    act10, act25 = b >= 0.10 * IDSS10, b >= 0.25 * IDSS10
    out["transfer_vds10"] = {
        "max_abs_error_pct_idss": float(np.abs(a - b).max() / IDSS10 * 100),
        "at_vgs": float(vg[np.argmax(np.abs(a - b))]),
        "max_rel_error_pct_id_ge_10pct_idss": float(np.abs(a[act10] / b[act10] - 1).max() * 100),
        "max_rel_error_pct_id_ge_25pct_idss": float(np.abs(a[act25] / b[act25] - 1).max() * 100),
        "gm_max_rel_error_pct_id_ge_10pct_idss": float(np.abs(ga[act10] / gb[act10] - 1).max() * 100),
        "gm_max_rel_error_pct_id_ge_25pct_idss": float(np.abs(ga[act25] / gb[act25] - 1).max() * 100),
        "current_at_vto_uA": float(a[np.argmin(np.abs(vg - VTO))] * 1e6),
    }
    # output characteristics: Vds 0..20 V at Vgs 0 .. -0.5 V
    vd = np.linspace(0, 20, 8001)
    worst = 0.0; per = {}
    for g in (0.0, -0.1, -0.2, -0.3, -0.4, -0.5):
        a, _, _ = jfet("smooth", g, vd); b, _, _ = jfet("level1", g, vd)
        e = float(np.abs(a - b).max() / IDSS10 * 100); per[f"{g:+.1f}"] = e; worst = max(worst, e)
    out["output_characteristics_max_abs_error_pct_idss"] = {"worst": worst, "by_vgs": per}
    # the datasheet (Fairchild/onsemi J201)
    vgo = np.linspace(-1.5, -0.3, 120001)
    i20, _, _ = jfet("smooth", vgo, 20.0)
    l20, _, _ = jfet("level1", vgo, 20.0)
    sm = lambda i: float(vgo[np.argmin(np.abs(np.log(np.maximum(i, 1e-30)) - np.log(1e-8)))])
    idss, yfs, _ = jfet("smooth", 0.0, 20.0)
    sub_a, _, _ = jfet("smooth", VTO - 0.60, 5.0); sub_b, _, _ = jfet("smooth", VTO - 0.66, 5.0)
    out["datasheet"] = {
        "idss_mA (0.2-1.0)": float(idss * 1e3), "yfs_mS (>= 0.5)": float(yfs * 1e3),
        "vgs_off_at_10nA_V (-0.3..-1.5)": sm(i20), "level1_vgs_off_at_10nA_V": float(VTO + np.sqrt(1e-8 / (BETA * (1 + 20 * LAM)))),
        "subthreshold_mV_per_decade": float(60 / np.log10(sub_a / sub_b)),
    }
    # Hanwell's stages: bias point and the DC transfer curve
    vin = np.linspace(-2.5, 0.6, 3101)
    out["stages"] = {}
    for name, kw in STAGES.items():
        q = {m: stage(m, np.zeros(1), **kw)[0] for m in ("smooth", "level1")}
        ya, yb = stage("smooth", vin, **kw), stage("level1", vin, **kw)
        iq = (30 - q["level1"]) / kw["rd"]
        on = (30 - yb) / kw["rd"] >= 0.1 * iq          # where level 1 still conducts 10% of its bias current
        h = 1e-4; g = {m: float((stage(m, np.array([h]), **kw)[0] - stage(m, np.array([-h]), **kw)[0]) / (2 * h)) for m in ("smooth", "level1")}
        out["stages"][name] = {
            "bias_drain_V": {k: float(v) for k, v in q.items()},
            "bias_current_change_pct": float(((30 - q["smooth"]) / (30 - q["level1"]) - 1) * 100),
            "small_signal_gain": g,
            "transfer_max_abs_error_mV_where_level1_ge_10pct_Iq": float(np.abs(ya - yb)[on].max() * 1e3),
            "transfer_max_abs_error_mV_anywhere": float(np.abs(ya - yb).max() * 1e3),
            "cutoff_edge_vin_V": float(vin[on][0]),
        }
    return out


def spice():
    """the C++ (rs_measure jfet smooth) against the committed ngspice sweeps of the J201 channel"""
    text = open(os.path.join(rsm.ROOT, "tests", "data", "jfet_ngspice.h")).read()
    body = re.search(r"kJ201Spice\[\d+\] = \{(.*?)\};", text, re.S).group(1)
    pts = np.array([[float(x) for x in t.split(",")] for t in re.findall(r"\{([^{}]*)\}", body)])
    vgs, vds, isp = pts.T
    ic, _, _ = jfet("smooth", vgs, vds)
    vc = np.where(vds >= 0, vgs, vgs - vds)
    live = ((vc - VTO) / 0.051704 >= -10) & (np.abs(isp) > 1e-18)
    return {"points": int(len(pts)), "max_rel_error": float(np.max(np.abs(ic[live] / isp[live] - 1))),
            "points_below_ngspice_cutoff": int((~live).sum()),
            "max_abs_error_below_ngspice_cutoff_A": float(np.max(np.abs(ic[~live] - isp[~live])))}


def aliasing():
    """below-f0 aliasing of one stage; the first cases reach cutoff only, the last also drive the drain into the triode
    knee (level 1's other curvature jump), where the smooth card's knee (Z) is varied as well"""
    out = {}
    # the cold clipper cuts off below -0.60 V in and reaches the knee only above +1.9 V; V1 and V2a reach the knee about as
    # soon as cutoff (V1: cutoff at -0.37 V in, the knee at +0.39 V), so they appear only in the second group
    cut = [("cold clipper (Rd 68k, Rs 4.7k)", a) for a in (0.75, 1.0, 1.5)]
    knee = [("V1 (Rd 39k, Rs 1.2k bypassed)", 0.6), ("cold clipper (Rd 68k, Rs 4.7k)", 2.0), ("V2a (Rd 100k, Rs 2.2k)", 0.7)]
    for name, amp in cut + knee:
        kw = STAGES[name]
        runs = [("level1_384k", "level1", 1, {}), ("smooth_384k", "smooth", 1, {}), ("level1_768k", "level1", 2, {})]
        if (name, amp) in knee: runs += [("smooth_z0.1_384k", "smooth", 1, {"z": 0.1}), ("smooth_z0.5_384k", "smooth", 1, {"z": 0.5})]
        row = {}
        for label, model, os_, extra in runs:
            n, f0 = (1 << 20) * os_, 7201                      # f0 = 7201 * 384000 / 2^20 = 2637.1 Hz at either rate
            rate = 384000.0 * os_
            y = stage(model, rsm.periodic_sine(f0, n, amp), **kw, **extra)
            Y = np.abs(np.fft.rfft(y[4096:4096 + n])) ** 2
            k = np.arange(len(Y)); fund = Y[f0]
            below = (k >= 1) & (k < f0)
            img = abs(146 * f0 - n) if os_ == 1 else abs(291 * f0 - n)   # the 146th (291st at 768k) harmonic's image
            row[label] = {
                "alias_db_re_total": rsm.alias(y, f0, n),
                "alias_below_f0_db_re_total": rsm.alias(y, f0, n, below_bin=f0),
                "worst_line_below_f0_db_re_fundamental": float(10 * np.log10(Y[below].max() / fund)),
                "worst_line_below_f0_hz": float(k[below][np.argmax(Y[below])] * rate / n),
                "harmonic_image_hz": float(img * rate / n),
                "harmonic_image_db_re_fundamental": float(10 * np.log10(Y[img] / fund + 1e-300)),
                "drain_min_max_V": [float(y.min()), float(y.max())],
            }
        key = f"{name}, {amp:g} V peak" + (" (cutoff and triode knee)" if (name, amp) in knee else " (cutoff only)")
        out[key] = row
        print(f"{key}: below f0 " + ", ".join(f"{l} {r['alias_below_f0_db_re_total']:.1f} dB" for l, r in row.items())
              + f"; image of the 146th harmonic at {row['level1_384k']['harmonic_image_hz']:.0f} Hz: "
              + ", ".join(f"{l} {r['harmonic_image_db_re_fundamental']:.1f}" for l, r in list(row.items())[:2]) + " dB re f0", flush=True)
    return out


def knee():
    """the measured knee (j201::kMeasured, Z = 8, fitted to the J201's datasheet output curves) against the smooth card
    (Z = 0.01, level 1's knee) and level 1: output-curve shape, Hanwell's stages, and aliasing at the triode-knee drives"""
    out = {"fit": json.load(open(os.path.join(rsm.ROOT, "docs", "measurements", "jfet_knee.json")))["level1_like_z0.01_vs_chosen"]}
    # the shape: Id / Id(20 V) at Vds = k Vgt
    shape = {}
    for vg in (0.0, -0.3):
        vgt = 0.051704 * np.logaddexp(0, (vg - VTO) / 0.051704)
        vds = np.array([0.25, 0.5, 1.0, 1.5, 2.0, 3.0]) * vgt
        row = {}
        for m in ("level1", "smooth", "measured"):
            i, _, _ = jfet(m, vg, vds); isat, _, _ = jfet(m, vg, 20.0)
            row[m] = [round(float(v), 4) for v in i / isat / (1 + LAM * vds) * (1 + LAM * 20)]
        shape[f"Vgs {vg:+.1f} V (Vgt {vgt:.3f} V), Vds/Vgt = 0.25 0.5 1 1.5 2 3"] = row
    out["id_over_saturated"] = shape
    vin = np.linspace(-2.5, 1.5, 4001)
    st = {}
    for name, kw in STAGES.items():
        y = {m: stage(m, vin, **kw) for m in ("level1", "smooth", "measured")}
        q = {m: float(stage(m, np.zeros(1), **kw)[0]) for m in y}
        h = 1e-4
        g = {m: float((stage(m, np.array([h]), **kw)[0] - stage(m, np.array([-h]), **kw)[0]) / (2 * h)) for m in y}
        d = np.abs(y["measured"] - y["smooth"])
        st[name] = {"bias_drain_V": q, "small_signal_gain": g,
                    "measured_vs_smooth_max_abs_mV": float(d.max() * 1e3), "at_vin_V": float(vin[np.argmax(d)]),
                    "drain_at_vin_V": {m: float(y[m][np.argmax(d)]) for m in y},
                    "measured_vs_smooth_max_abs_mV_vin_-0.5_to_0.5": float(d[np.abs(vin) <= 0.5].max() * 1e3)}
    out["stages"] = st
    al = {}
    for name, amp in (("V1 (Rd 39k, Rs 1.2k bypassed)", 0.6), ("cold clipper (Rd 68k, Rs 4.7k)", 2.0), ("V2a (Rd 100k, Rs 2.2k)", 0.7)):
        n, f0 = 1 << 20, 7201
        x = rsm.periodic_sine(f0, n, amp)
        row = {}
        for m in ("level1", "smooth", "measured", "measured-fast"):
            yy = stage(m, x, **STAGES[name])
            Y = np.abs(np.fft.rfft(yy[4096:4096 + n])) ** 2
            img = abs(146 * f0 - n)
            row[m] = {"alias_below_f0_db_re_total": rsm.alias(yy, f0, n, below_bin=f0),
                      "alias_db_re_total": rsm.alias(yy, f0, n),
                      "harmonic_image_1014Hz_db_re_fundamental": float(10 * np.log10(Y[img] / Y[f0] + 1e-300))}
        al[f"{name}, {amp:g} V peak"] = row
        print("knee aliasing", name, amp, {m: round(r["alias_below_f0_db_re_total"], 1) for m, r in row.items()}, flush=True)
    out["aliasing_384k"] = al
    return out


def fast_path():
    """FastParkerSkellern<j201::Smooth> against the exact model: the current on a grid, Hanwell's stage transfer
    curves, and the aliasing of the cutoff-only and knee cases"""
    vg, vd = np.meshgrid(np.linspace(-1.6, 0.5, 1401), np.linspace(-2, 30, 641))
    a, ga, da = jfet("smooth", vg, vd); b, gb, db = jfet("fast", vg, vd)
    live = np.abs(a) > 1e-3 * IDSS10
    out = {"id_max_rel_error_where_above_0.1pct_idss": float(np.max(np.abs(b[live] / a[live] - 1))),
           "id_max_abs_error_pct_idss": float(np.max(np.abs(b - a)) / IDSS10 * 100),
           "gm_max_rel_error_where_above_0.1pct_idss": float(np.max(np.abs(gb[live] - ga[live]) / (np.abs(ga[live]) + 1e-3 * IDSS10)))}
    vin = np.linspace(-2.5, 0.6, 3101)
    out["stage_transfer_max_abs_error_uV"] = {k: float(np.abs(stage("fast", vin, **kw) - stage("smooth", vin, **kw)).max() * 1e6)
                                              for k, kw in STAGES.items()}
    al = {}
    for name, amp in (("cold clipper (Rd 68k, Rs 4.7k)", 1.0), ("V1 (Rd 39k, Rs 1.2k bypassed)", 0.6)):
        n, f0 = 1 << 20, 7201
        x = rsm.periodic_sine(f0, n, amp)
        al[f"{name}, {amp:g} V peak"] = {m: rsm.alias(stage(m, x, **STAGES[name]), f0, n, below_bin=f0) for m in ("smooth", "fast")}
    out["alias_below_f0_db_re_total_384k"] = al
    return out


def cost():
    """ns per evaluation (with gm and gds), level 1 / exact / fast path, by regime: 'chain' is the latency in a dependent
    chain (each evaluation's inputs nudged by the previous result, as in a Newton solve; the loop's own cost is
    chain_loop), 'thru' the throughput of independent evaluations"""
    r = subprocess.run(["nice", "-n", "19", rsm.exe("rs_bench")], capture_output=True, text=True, check=True)
    rows = [json.loads(l) for l in r.stdout.splitlines() if '"jfet' in l]
    return {d.get("regime", d["what"]): d for d in rows}


def main():
    res = {"fit": fit()}
    print(json.dumps(res["fit"], indent=1))
    res["ngspice_level2"] = spice()
    print("vs ngspice:", res["ngspice_level2"])
    res["aliasing_384k"] = aliasing()
    res["fast_path"] = fast_path()
    res["measured_knee"] = knee()
    print("measured knee:", json.dumps(res["measured_knee"], indent=1))
    print("fast path:", json.dumps(res["fast_path"], indent=1))
    res["cost_ns"] = cost()
    print("cost:", res["cost_ns"])
    rsm.save("jfet", res)


if __name__ == "__main__":
    main()
