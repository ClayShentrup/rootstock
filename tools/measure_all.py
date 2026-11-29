#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Run every measurement script (docs/measurements/*.json). Heavy: run under nice on a shared machine."""
import runpy, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
for m in ("oversampling", "adaa", "polyblamp", "zdf", "knobs", "guards", "jfet"):
    print(f"==== {m}", flush=True)
    runpy.run_path(os.path.join(here, f"measure_{m}.py"), run_name="__main__")
