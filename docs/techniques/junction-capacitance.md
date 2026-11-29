# Junction capacitances in a per-sample solve

**Header:** `include/rootstock/dsp/junction.h` (`DepletionCharge<Card>`, `Bdf2Junction<Card>`, `j201::Junctions`).
**Status:** our method (the integration choice and the stage formulation); the charge law is SPICE's.

## Why they matter
A JFET's gate junctions are small (the J201's Cgs0 3.0 pF, Cgd0 4.06 pF), so it is tempting to leave them out. Behind a
high-impedance gate they are not small: Cgd is multiplied by the stage's gain (Miller), and a gate fed through 47k or a volume pot
sees tens of picofarads. On the UH-20, ngspice with and without them (Drive 5, the Drive stage's 47k gate stopper) moved the speaker
by -3.5 degrees and -0.27 dB at 2 kHz and by -7 to -8.4 degrees and -0.7 dB at 12.7-16 kHz. That was the whole of the engine's
remaining in-band disagreement with its netlist.

## The charge law
SPICE's diode depletion charge, per junction (Cjo, M, Vj, Fc), with its linear-capacitance extension past Fc Vj (see the header).
The capacitance is nonlinear: the J201's Cgd at 10 V reverse bias is 30% of Cgd0, so a drain swinging rail to rail modulates its
own Miller capacitance. `DepletionCharge::q` tabulates the exact charge and capacitance (cubic Hermite, 1/16 V knots below -4 V,
1/128 V above; within 1e-9 Cjo V of the exact charge, about 18 kB), and returns the interpolant's own derivative as the capacitance,
so a Newton's Jacobian is consistent with the charge it integrates.

## Integrating it: BDF2, not the trapezoidal rule
A junction behind a stiff source is a pole far beyond Nyquist (a gate behind 1k: 3 ns against a 2.6 us sample at 384 kHz).

| method | stiff pole | in-band error (16 kHz, 384 kHz) |
|---|---|---|
| trapezoidal | z -> -1: Nyquist ringing that decays over thousands of samples | theta^2/12 of the reactance (frequency warp) |
| backward Euler | z -> 0 (L-stable) | a damping term theta/2 of the reactance: about 0.2 dB on a Miller-loaded gate behind 47k |
| **BDF2** (Gear-2) | z -> 0 (L-stable) | theta^2/3 of the reactance plus theta^3/4 damping: under 0.02 dB there |

with theta = 2 pi f T. The companion is i = (3 q_n - 4 q_n-1 + q_n-2) / (2 T).

## Inside the solve: linearize, solve, re-linearize
`Bdf2Junction` linearizes the charge about a predicted voltage (quadratic extrapolation), q(v) ~ q(vp) + C(vp)(v - vp), so this sample
the junction is a conductance and a current, i = g v + h. The circuit solve then treats it as linear. After the solve, if the
junction's voltage landed more than TOL_V (1 mV) from vp, the caller re-linearizes there and solves again: Newton on the charge, so the
charge law holds at every sample. The charge kept is the linearized one the solved current moved (it differs from q(v) by
C' TOL_V^2 / 2 < 1e-18 C), so the network's delivered charge and the junction's charge agree exactly. On a guitar DI the prediction
misses by more than 1 mV in about 1 sample in 100,000; on the hardest edges in a few percent.

## A JFET stage with both junctions (our method, UH-20 `JStage::tickCap`)
With both junctions as companions, the gate's network as its Thevenin (vth, rth), the source network as vs = s0 + z i and the drain's
linear load, every node is linear in two currents: the channel's I and the gate junction's conduction Ig. One 3x3 solve per sample
(its adjugate over one determinant) gives vgs = a0 + aI I + aG Ig and vds = b0 + bI I + bG Ig, so
- while the gate does not conduct, the stage is one equation in I (the same bracketed Newton as without the junctions, with these
  slopes; aI now carries the Miller feedback through the gate's source impedance);
- while it does, Ig follows from the gate clamp against the Thevenin (a0 + aI I, -aG) for each trial I, nested as before.
The current to inject back into the gate's network is Ig plus both junctions' currents. A long-tailed pair is the same with four
junctions and the tail voltage, both channel currents and the loaded drain as unknowns; the Jacobian's sparsity gives each Newton
step in closed form.

## Measured (UH-20, ngspice J201MX, small signal at the speaker)
| | 2 kHz | 8 kHz | 12.7 kHz | 16 kHz |
|---|---|---|---|---|
| Drive 5, without the junctions | +3.6 deg, +0.31 dB | +5.3 deg, +0.69 dB | +7.1 deg, +0.69 dB | +8.5 deg, +0.66 dB |
| Drive 5, with them (and the LM3886's GBW) | +0.04 deg, +0.03 dB | +0.07 deg, +0.01 dB | +0.05 deg, -0.04 dB | -0.01 deg, -0.09 dB |
| Drive 0, with them | +0.03 deg, +0.03 dB | +0.06 deg, +0.01 dB | +0.03 deg, -0.01 dB | -0.04 deg, -0.04 dB |

## Where it is used
UH-20 v0.5.0 (Q1, the Drive stage, Q2, Q3 and the power section's pair). Hanwell and Rindu: their J201s carry the same card.
