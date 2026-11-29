# SPDX-License-Identifier: AGPL-3.0-or-later
"""Shared helpers for Rootstock's measurement scripts: run the C++ renderer (rs_measure), integer-bin aliasing metrics,
and write results to docs/measurements/<name>.json."""
import json, os, subprocess, sys
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.environ.get("ROOTSTOCK_BUILD", os.path.join(ROOT, "build"))

def exe(name):
    p = os.path.join(BUILD, name)
    if not os.path.exists(p):
        sys.exit(f"{p} not found: build first (cmake -S . -B build && cmake --build build), or set ROOTSTOCK_BUILD")
    return p

def run(args, x=None):
    """rs_measure args; x (float64 array) on stdin; returns float64 array from stdout"""
    r = subprocess.run(["nice", "-n", "19", exe("rs_measure")] + [str(a) for a in args],
                       input=None if x is None else np.asarray(x, np.float64).tobytes(), capture_output=True, check=True)
    return np.frombuffer(r.stdout, np.float64)

def process(name, x, **kv):
    return run(["process", name] + [f"{k}={v}" for k, v in kv.items()], x)

def periodic_sine(f0_bin, n, amp=1.0, warm=4096):
    """a sine on FFT bin f0_bin of an n-point FFT, with `warm` samples of lead-in (dropped by alias())"""
    t = np.arange(n + warm) - warm
    return amp * np.sin(2 * np.pi * f0_bin * t / n)

def alias(y, f0_bin, n, warm=4096, below_bin=None, upto_bin=None):
    """power off the harmonic bins (rectangular window, exact bins), relative to the total, dB; optionally only aliases
    below a bin (e.g. under the fundamental) or up to a bin (e.g. 20 kHz)"""
    y = np.asarray(y[warm:warm + n])
    Y = np.abs(np.fft.rfft(y)) ** 2
    k = np.arange(len(Y))
    sel = (k >= 1) & (k < n // 2)
    tot = Y[sel].sum()
    m = sel & (k % f0_bin != 0)
    if below_bin: m &= k < below_bin
    if upto_bin: m &= k <= upto_bin
    return 10 * np.log10(Y[m].sum() / tot + 1e-300)

def save(name, data):
    os.makedirs(os.path.join(ROOT, "docs", "measurements"), exist_ok=True)
    p = os.path.join(ROOT, "docs", "measurements", name + ".json")
    with open(p, "w") as f:
        json.dump(data, f, indent=1, sort_keys=True)
    print(f"wrote {os.path.relpath(p, ROOT)}")

def db(x): return 20 * np.log10(np.maximum(np.abs(x), 1e-300))
