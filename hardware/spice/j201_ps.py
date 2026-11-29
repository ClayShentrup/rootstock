# SPDX-License-Identifier: AGPL-3.0-or-later
"""The smooth J201 (j201_ps.lib's channel; rootstock::dsp::j201::kSmooth) in numpy, for design scripts that fit stages
quickly before the final ngspice check: a drop-in for the amps' hardware/spice/j201.py (level 1), same function names.
ids() is ngspice's NJF level=2 drain current (checked against its DC sweeps by tools/jfet_spice.py --check), except that
ngspice zeroes it below Vgs - Vto = -10 Vst (under 7.3 fA for this card) where this continues the exponential."""
import numpy as np
BETA, VTO, LAM, VST, Z, XI, VBI = 1.304e-3, -0.5961, 2.8e-3, 0.051704, 0.01, 1000.0, 0.5
Z_MEASURED = 8.0   # the knee fitted to the J201's datasheet output curves (j201::kMeasured, .model J201M)
IS, VT = 114.5e-15, 0.025852


def ps_ids(vgs, vds, beta=BETA, vto=VTO, lam=LAM, vst=VST, z=Z, xi=XI, vbi=VBI):
    """ngspice's NJF level=2 drain current (P = Q = 2, MVST = 0) for any card; any sign of vds (reverse mode swaps
    source and drain, as ngspice does)"""
    vgs = np.asarray(vgs, float); vds = np.asarray(vds, float)
    rev = vds < 0
    vg = np.where(rev, vgs - vds, vgs); vd = np.abs(vds)
    vgt = vst * np.logaddexp(0.0, (vg - vto) / vst)
    k = xi * (vbi - vto); s = k * vgt / (k + vgt)
    u = np.sqrt(1 + z) * vd
    den = np.sqrt((u + s) ** 2 + z * s * s) + np.sqrt((u - s) ** 2 + z * s * s)
    vdt = np.divide(2 * u * s, den, out=np.zeros_like(den), where=den > 0)
    i = beta * vdt * (2 * vgt - vdt) * (1 + lam * vd)
    return np.where(rev, -i, i)


def ids(vgs, vds):
    """the smooth J201 (j201::kSmooth): drain current for any sign of vds"""
    return ps_ids(vgs, vds)


def ids_measured(vgs, vds):
    """the J201 with the measured knee (j201::kMeasured)"""
    return ps_ids(vgs, vds, z=Z_MEASURED)


def igs(vgs):
    """the gate junction (diffusion only, as hardware/spice/j201.py)"""
    return IS * (np.exp(np.minimum(np.asarray(vgs, float) / VT, 60.0)) - 1)
