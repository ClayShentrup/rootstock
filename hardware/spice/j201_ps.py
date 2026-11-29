# SPDX-License-Identifier: AGPL-3.0-or-later
"""The smooth J201 (j201_ps.lib's channel; rootstock::dsp::j201::kSmooth) in numpy, for design scripts that fit stages
quickly before the final ngspice check: a drop-in for the amps' hardware/spice/j201.py (level 1), same function names.
ids() is ngspice's NJF level=2 drain current (checked against its DC sweeps by tools/jfet_spice.py --check), except that
ngspice zeroes it below Vgs - Vto = -10 Vst (under 7.3 fA for this card) where this continues the exponential."""
import numpy as np
BETA, VTO, LAM, VST, Z, XI, VBI = 1.304e-3, -0.5961, 2.8e-3, 0.051704, 0.01, 1000.0, 0.5
IS, VT = 114.5e-15, 0.025852


def ids(vgs, vds):
    """drain current for any sign of vds (reverse mode swaps source and drain, as ngspice does)"""
    vgs = np.asarray(vgs, float); vds = np.asarray(vds, float)
    rev = vds < 0
    vg = np.where(rev, vgs - vds, vgs); vd = np.abs(vds)
    vgt = VST * np.logaddexp(0.0, (vg - VTO) / VST)
    k = XI * (VBI - VTO); s = k * vgt / (k + vgt)
    u = np.sqrt(1 + Z) * vd
    den = np.sqrt((u + s) ** 2 + Z * s * s) + np.sqrt((u - s) ** 2 + Z * s * s)
    vdt = np.divide(2 * u * s, den, out=np.zeros_like(den), where=den > 0)
    i = BETA * vdt * (2 * vgt - vdt) * (1 + LAM * vd)
    return np.where(rev, -i, i)


def igs(vgs):
    """the gate junction (diffusion only, as hardware/spice/j201.py)"""
    return IS * (np.exp(np.minimum(np.asarray(vgs, float) / VT, 60.0)) - 1)
