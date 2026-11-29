#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Guards: a stateful stage hit by one NaN, unguarded (it never recovers) and guarded (reset, silence, fade back in),
and the guards' cost per sample (from rs_bench)."""
import json, subprocess
import numpy as np
import rsm

def main():
    rate = 48000
    x = 0.5 * np.sin(2 * np.pi * 220 * np.arange(rate) / rate)
    x[rate // 4] = np.nan
    kw = dict(rate=rate, drive=4, bound=10, hold=64, fade=0.02)
    y = rsm.process("guard-tanh", x, **kw)
    clean = rsm.process("guard-tanh", np.nan_to_num(x), **kw)   # the same input with the NaN replaced by 0
    k = rate // 4
    after = np.abs(y[k:])
    off = np.where(np.abs(y - clean) > 1e-3 * np.abs(clean).max())[0]
    recovered = int(off.max() - k + 1) if len(off) else 0   # samples until the guarded output rejoins the clean one
    r = subprocess.run(["nice", "-n", "19", rsm.exe("rs_bench")], capture_output=True, text=True, check=True)
    nl = [json.loads(l) for l in r.stdout.splitlines() if '"nonlinear"' in l][0]
    res = {"nan_at_sample": k, "all_finite_after": bool(np.isfinite(y).all()), "samples_to_rejoin_clean_output": recovered,
           "ms_to_rejoin": recovered / rate * 1000, "peak_after": float(after.max()),
           "cost_ns_per_sample": {"guard_check": nl["guard"], "sanitize": nl["sanitize"]}}
    print(res)
    rsm.save("guards", res)

if __name__ == "__main__":
    main()
