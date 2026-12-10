# A smooth JFET cutoff (the Parker-Skellern J201)

**Header:** `rootstock/dsp/jfet.h` (`ParkerSkellern`, `FastParkerSkellern<Card>`, `ShichmanHodges`, `JfetEval`; cards
`j201::kSmooth` / `j201::Smooth`, `j201::kMeasured` / `j201::Measured`, `j201::kLevel1`)
**Model cards:** `hardware/spice/j201_ps.lib` (`.model J201`, `.subckt J201X`); the level-1 original, `hardware/spice/j201.lib`;
a numpy twin for design scripts, `hardware/spice/j201_ps.py`
**Tools:** `tools/jfet_spice.py` (ngspice sweeps → `tests/data/jfet_ngspice.h`; the generated series coefficients);
`tools/digitize_chart.py` and `tools/fit_j201_knee.py` (the measured knee, from `hardware/spice/data/j201_vishay_output.json`)
**Measurements:** `tools/measure_jfet.py` → `docs/measurements/jfet.json`

## What it is

A J201 model whose drain current is smooth from deep cutoff through saturation. It runs in ngspice (the JFET's level 2,
Parker and Skellern's model), and the same equations run in the plug-ins. Above threshold it is the level-1 J201 the amps
use now, to within 0.11% of the current from a quarter of IDSS up. Below threshold it keeps conducting, at 60 mV per decade,
as a real JFET does.

## Why: level 1 puts a corner at Vto

All three amps simulate their J201s with SPICE's level-1 JFET (Shichman-Hodges), the vendor card in `j201.lib`:

```
Id = Beta (Vgs − Vto)² (1 + Lambda Vds)      above threshold, in saturation
Id = 0                                       at and below Vto
```

At Vgs = Vto the current and its slope both reach zero, but the curvature jumps from 2 Beta to 0. A real JFET has no such
corner. Below pinch-off the channel is a potential barrier that the gate lowers, and electrons diffuse over it: the current
falls exponentially, about a decade per 60 mV in the ideal long-channel device (Sze and Ng, ch. 7). The corner is an artefact
of the model.

The artefact is audible through aliasing. A function whose second derivative jumps puts out harmonics that fall only as
1/k³ (18 dB per octave of harmonic number). Oversampling moves the folding frequency, but harmonics far above it remain. The
UH-20's probe found lines like the 146th harmonic of a 2637 Hz note: 146 × 2637 = 385.0 kHz, which folds at 384 kHz (48 kHz × 8)
to 1002 Hz, well below the fundamental where nothing masks it. At Volume, Drive and Master 10, this was the dominant source of
masked-audible aliasing, and 16x oversampling everywhere did not fix it. A circuit-faithful fix removes the corner itself.

## The model

Parker and Skellern's model (1997) replaces the overdrive Vgs − Vto by a softplus of it, and level 1's sharp triode knee by a
smooth minimum. ngspice implements it as `NJF level=2`. The DC part, with its trapping and self-heating terms off:

```
Vst  = VST (1 + MVST Vds)
Vgt  = Vst ln(1 + exp((Vgs − Vto) / Vst))                          the effective overdrive (softplus)
Vsat = XI (VBI − Vto) Vgt / (XI (VBI − Vto) + Vgt)
Vdp  = Vds (P/Q) (Vgt / (VBI − Vto))^(P − Q)
Vdt  = (Vsat/2) [ √((Vdp √(1+Z)/Vsat + 1)² + Z) − √((Vdp √(1+Z)/Vsat − 1)² + Z) ]
Id   = BETA [ Vgt^Q − (Vgt − Vdt)^Q ] (1 + LAMBDA |Vds|)               Vds < 0: source and drain swap
```

With P = Q = 2, Vst → 0 and Z → 0 this is level 1 exactly: Vgt becomes max(Vgs − Vto, 0), Vdt becomes min(Vds, Vgt), and
Id = Beta Vdt (2 Vgt − Vdt) is level 1's triode and saturation laws in one expression.

What the softplus does:
- **Far above threshold** Vgt = (Vgs − Vto) + Vst ln(1 + e^−x), x = (Vgs − Vto)/Vst. The correction falls exponentially, so
  level 1's Beta, Vto and Lambda carry over unchanged and the stages' voicing stays.
- **Below threshold** Id ≈ Beta Vst² exp(2 (Vgs − Vto) / Vst): an exponential with slope factor n kT/q = Vst/2.
- **Through threshold** it is C-infinity. It is the interpolation ln²(1 + e^(x/2)) of the EKV MOSFET model (Enz,
  Krummenacher and Vittoz 1995), which joins weak and strong inversion with the right asymptote on both sides. Here it is
  applied to the JFET's own threshold.

Why level 2 and not level 1 plus a home-made extension: ngspice runs it as a built-in device, so every amp's netlist keeps
using a stock SPICE model, and the C++ can be checked against ngspice to rounding (below). A behavioural-source extension
would be a second implementation to keep in step with the first.

## The fit

| Parameter | Value | From |
|---|---|---|
| BETA, VTO, LAMBDA | 1.304 mA/V², −0.5961 V, 2.8 m/V | the vendor level-1 card, unchanged |
| P, Q | 2, 2 | Shockley's square law, as level 1 |
| VST | 51.704 mV = 2 kT/q at 300 K | n = 1: the ideal JFET subthreshold slope, 59.5 mV/decade |
| MVST | 0 | no drain-induced barrier lowering in the vendor card to carry over |
| Z | 0.01 | a knee within 0.33% of IDSS of level 1's. The J201's real knee is much softer: `kMeasured`, Z = 8, below |
| XI | 1000 | no early saturation (Vsat = Vgt to 3 × 10⁻⁷) |
| VBI | 0.5 V | level 1's junction potential Pb |

**Why n = 1.** In a JFET the gate is a junction on the channel itself: there is no oxide between gate and channel to divide
the gate's control of the barrier, as there is in a MOSFET (where n = 1.2–1.5). In the one-dimensional theory of a fully
depleted channel the barrier follows the gate one for one, which gives n = 1 and 60 mV/decade. Two-dimensional effects at the
drain can only raise n, and a larger n would also move the active region further from level 1 (n = 1.25: 3.6% error at 10%
of IDSS; n = 1.5: 7.1%, against 1.4% at n = 1). So n = 1 is both the physical bound and the closest match.

**Above threshold** (`fit` in the measurements; IDSS = 0.4763 mA at Vds 10 V):

| Quantity | Smooth vs level 1 |
|---|---|
| Saturated transfer (Vds 10 V), worst \|ΔId\| anywhere | 0.55% of IDSS, at Vgs = −0.553 V, just above Vto |
| … relative, where Id ≥ 10% of IDSS | 1.42% |
| … relative, where Id ≥ 25% of IDSS | 0.11% |
| gm, where Id ≥ 10% / 25% of IDSS | 1.85% / 0.26% |
| Output characteristics (Vds 0–20 V, Vgs 0 to −0.5 V), worst \|ΔId\| | 0.43% of IDSS |
| Current at Vgs = Vto | 1.72 µA (level 1: 0) |

**Against the datasheet** (Fairchild/onsemi J201):

| | Datasheet | Smooth | Level 1 |
|---|---|---|---|
| IDSS (Vds 20 V) | 0.2–1.0 mA | 0.489 mA | 0.489 mA |
| VGS(off) at Id = 10 nA (Vds 20 V) | −0.3 to −1.5 V | −0.747 V | −0.593 V |
| yfs (Vds 20 V) | ≥ 0.5 mS | 1.64 mS | 1.64 mS |
| Below threshold | (real conduction) | 59.5 mV/decade | none |

The datasheet's VGS(off) is a current, 10 nA, not an extrapolation. A smooth model reaches it 0.15 V below the square law's
Vto, as a real device does. The level-1 card can only put it 2.7 mV above Vto.

**Hanwell's stages** (30 V rail; the DC transfer from the gate to the drain):

| Stage | Bias current change | Gain, level 1 → smooth | Transfer error where level 1 conducts ≥ 10% of Iq | Worst anywhere (at cutoff) |
|---|---|---|---|---|
| V1 (Rd 39k, Rs 1.2k bypassed) | +0.010% | -39.16 → -39.13 | 67 mV | 108 mV |
| V2a (Rd 100k, Rs 2.2k) | +0.029% | -29.18 → -29.15 | 136 mV | 224 mV |
| cold clipper (Rd 68k, Rs 4.7k) | +0.115% | -10.88 → -10.85 | 90 mV | 130 mV |

The stages' bias points move by at most 0.11% of the current, and their gains by under 0.3%. The transfer curves differ only
at the cutoff edge, which is the point of the change.

## ngspice and the C++

`tools/jfet_spice.py --reference` drives ngspice's own level-2 device on DC sweeps:
- Vgs from −1.3 to +0.5 V in 20 mV steps;
- Vds at −2, −0.3, −0.05, 0, 0.02, 0.1, 0.3, 0.6, 1, 3, 10 and 25 V;
- two cards: the J201 channel, and a deliberately general card (P = 1.7, Q = 2.3, MVST, Z = 0.3, XI = 3) so that every term is
  exercised.

The C++ matches every point to 2.0 × 10⁻¹² relative (J201; 6 × 10⁻¹⁴ on the general card). That includes reverse mode, where
the drain acts as the source.

ngspice sets the current to exactly zero below Vgs − Vto = −10 Vst: below −1.113 V for this card, where the current is under
7.3 fA. The C++ continues the exponential. The difference, a step of 7 fA, is 1.5 × 10⁻¹¹ of IDSS, or 0.7 nV across a 100 k
drain resistor. CI re-runs ngspice (`--check`) on every push, and checks the numpy twin `j201_ps.py` against the same sweeps.

## Continuity (unit tests, `tests/test_jfet.cpp`)

The model has no regions, so the tests probe where level 1 has its boundaries, and where the implementation could have
one. They take one-sided limits of the value, the first derivatives and the second derivative.

- **Vgs = Vto** (level 1's cutoff, and the softplus's branch point): smooth to rounding at Vds = 0.05, 0.3, 1 and 10 V. The
  same test on level 1 finds its 2 Beta (1 + Lambda Vds) curvature jump, so the test does detect a jump.
- **Vds = Vgt and Vds = Vov** (level 1's triode/saturation boundary): smooth. Level 1 is C1 there.
- **Vds = 0**, the source/drain swap: C1, with a second-derivative jump of |4 Beta (1 − σ(x)) − 4 Lambda gds|. That is a
  property of the SPICE device. Above threshold only the Lambda term is left. Deep below threshold the jump is 4 Beta, but
  confined to |Vds| < Vgt, under a millivolt. The amps' stages never reverse Vds.
- **Everywhere else:** a sweep of the second derivative along Vgs at four drain voltages, in 0.1 mV steps, finds no jumps.
- **gm and gds** match central differences to 10⁻⁷ everywhere, on both cards and on level 1.
- **Deep cutoff:** the subthreshold slope is exactly Vst ln 10 / 2, and the current has no floor and no step: it reaches zero
  only by floating-point underflow, tens of volts below Vto.

## The antiderivative and the curvature bound

`saturationIntegral(Vgs)` is an antiderivative of the saturation asymptote Beta Vgt², for ADAA on a stage that stays saturated.
It has a closed form, F = Beta Vst³ G(x), where

```
G(u) = ∫_{−∞}^{u} ln²(1 + e^v) dv
     = u L² − (2/3) L³ − 2 L Li₂(y) − 2 Li₃(y) + 2 ζ(3),      L = ln(1 + e^u),  y = 1 / (1 + e^u)
```

(substitute t = e^u: the integral of ln²(1 + t)/t). It is evaluated two ways:
- for u ≥ −1.5, with Li₂ and Li₃ from their series in w = −ln(1 − y) ≤ 1.71 (Bernoulli coefficients; 30 terms; generated and
  checked by `jfet_spice.py --series`);
- below, by the power series Σ (−1)ⁿ 2 H_{n−1} tⁿ / n².

It is accurate to 10⁻¹⁵ absolute in units of Beta Vst³, against quadrature. Far above threshold G = u³/3 + 2 ζ(3). The
saturated current differs from Beta Vgt² by a factor (1 − (Vgt / (XI (VBI − Vto) + Vgt))²), at most 3 × 10⁻⁷ for this card.

Solvers that stop early on a curvature bound need new constants:
- **The saturation curvature** d²(Beta Vgt²)/dVgs² = 2 Beta (σ² + (Vgt/Vst) σ (1 − σ)) peaks at 2 Beta × 1.04533, 160 mV
  above Vto. The square law's is exactly 2 Beta. The value is in `ParkerSkellern::kCurvatureFactor` and
  `saturationCurvatureBound()`.
- **The full Hessian** of Id(Vgs, Vds) has a spectral norm of at most 3.255 Beta over Vgs ≤ 0.5 V and Vds ≤ 30 V. Level 1's is
  (1 + √5) Beta = 3.236 Beta in triode.

## Aliasing: one stage driven into cutoff

`measure_jfet.py` drives one J201 common-source stage with a 2637 Hz tone (bin 7201 of 2²⁰ at 384 kHz). The stage is
solved exactly at every sample; it is memoryless, so everything below the fundamental is aliasing. Hanwell's stage values are
used, at its 30 V rail. Below-f0 aliasing is in dB relative to the total; the image of the 146th harmonic (at 1014 Hz) is in
dB relative to the fundamental.

| Stage, drive | Level 1, 384 kHz | Smooth, 384 kHz | Level 1, 768 kHz | Smooth Z 0.1 / 0.5 | 1014 Hz image: level 1 → smooth |
|---|---|---|---|---|---|
| V1 (Rd 39k, Rs 1.2k bypassed), 0.6 V peak (cutoff and triode knee) | -89.1 | -90.8 | -97.2 | -97.4 / -102.8 | -105.3 → -102.0 |
| V2a (Rd 100k, Rs 2.2k), 0.7 V peak (cutoff and triode knee) | -91.8 | -92.7 | -104.8 | -98.4 / -112.1 | -93.5 → -94.7 |
| cold clipper (Rd 68k, Rs 4.7k), 0.75 V peak (cutoff only) | -121.1 | -248.5 | -134.6 | — | -121.5 → -321.0 |
| cold clipper (Rd 68k, Rs 4.7k), 1 V peak (cutoff only) | -113.9 | -247.6 | -127.2 | — | -114.0 → -255.3 |
| cold clipper (Rd 68k, Rs 4.7k), 1.5 V peak (cutoff only) | -104.9 | -179.1 | -123.0 | — | -116.3 → -182.9 |
| cold clipper (Rd 68k, Rs 4.7k), 2 V peak (cutoff and triode knee) | -95.2 | -100.0 | -111.1 | -112.3 / -143.3 | -106.2 → -102.8 |

(Values near −250 dB are the double-precision floor: no aliasing.)

What this shows:
- **Where the stage only reaches cutoff, the smooth model removes the aliasing:** to the numerical floor at 0.75 and 1 V
  peak (127 and 134 dB lower than level 1), and by 74 dB at 1.5 V, where the subthreshold transition itself is crossed in a
  few samples. Doubling the rate (level 1 at 768 kHz) gains only 13–18 dB.
- **Where the drain is also driven into the triode knee, the knee becomes the floor.** Level 1's knee is its other curvature
  jump: d²Id/dVds² goes from −2 Beta to 0 at Vds = Vov. With Z = 0.01 the smooth knee is still sharp on the time scale
  of these drain swings: a high-gain stage moves its drain by a few tenths of a volt per microsecond, so it crosses the knee
  in a fraction of a sample. A softer knee (Z = 0.1, 0.5) helps those cases, but moves the output characteristics:

  | Z | Output characteristics vs level 1 (worst \|ΔId\|) |
  |---|---|
  | 0.01 (the card) | 0.33% of IDSS |
  | 0.03 | 0.84% |
  | 0.1 | 2.1% |

  The smooth card keeps the knee close to level 1, so the voicing is kept. The J201's real knee is far softer. It is fitted
  to the J201's own output curves in [the measured knee](#the-measured-knee-j201kmeasured-j201measured) below, as
  `kMeasured`, an A/B for each amp.
- **Remaining aliasing in the hardest cases** is the stage's own steep waveform: smooth, but faster than the sample period.
  That is what oversampling and ADAA are for.

## The measured knee (`j201::kMeasured`, `j201::Measured`)

`kSmooth` keeps level 1's knee (Z = 0.01). That knee is as non-physical as level 1's cutoff. The square law reaches
saturation at Vds = Vgt with a curvature jump, and a real JFET rounds that corner off over volts. `kMeasured` is the
same card with Z fitted to the J201's own output characteristics, not to level 1.

**The data.** Vishay Siliconix's J/SST201 datasheet (Document 70233) plots typical output characteristics for two J201s,
VGS(off) = −0.7 V and −1.5 V, each:
- at low Vds (0–0.5 V and 0–1 V), where the knee is;
- to 20 V, for saturation.

`tools/digitize_chart.py` digitized all four charts from the PDF rendered at 600 dpi:
- pixels map to values between the charts' own grid lines, since the drafting isn't uniform;
- curve runs are separated from grid lines by thickness;
- every curve was checked by overlay.

The points are in `hardware/spice/data/j201_vishay_output.json`.
- **Not used:** the Fairchild/onsemi output curves, which are for a Process 52 device at VGS(off) = −4.5 V, not a J201.
- **Not found:** an independent published set of measured J201 curves.

**The fit** (`tools/fit_j201_knee.py` → `docs/measurements/jfet_knee.json`).
- For each device and each Z on a grid, Beta and Vto are fitted by least squares. Vst, P = Q = 2, Xi, Vbi and
  Lambda = 5 m/V (between the charts' slopes) are held.
- So the knee's shape is what's being fitted. Beta and Vto only scale it to each device.

RMS error over both charts, in % of each device's largest current:

| Device | Z = 0.01 | Z = 0.1 | Z = 1 | Z = 3 | Z = 8 | Z = 10 | Z = 30 | Z = 200 |
|---|---|---|---|---|---|---|---|---|
| VGS(off) = -0.7 V | 3.92 | 3.77 | 3.35 | 3.19 | 3.12 | 3.11 | 3.09 | 3.08 |
| VGS(off) = -1.5 V | 2.04 | 1.90 | 1.54 | 1.47 | 1.45 | 1.45 | 1.45 | 1.45 |

Both devices ask for a far softer knee than level 1's:
- The −1.5 V device has its optimum at Z ≈ 10–30.
- The −0.7 V device keeps improving slowly toward the model's softest shape.
- The chosen Z = 8 is the smallest grid value within 0.05 percentage points of each device's best. That is finer than
  the charts' drafting. Beyond it the shape barely changes.

The two charts of the −0.7 V device disagree with each other by up to 25% on the two lowest curves, which caps that
device's fit at about 3%. These are typical curves, as drafted by the maker. Measuring Clay's own J201s on a curve tracer
would settle Z per part.

**What the knee looks like**: Id as a fraction of its saturated value at Vds = k Vgt. It is the same at every Vgs,
since the knee scales with Vgt:

| Vds / Vgt | 0.25 | 0.5 | 1 | 1.5 | 2 | 3 |
|---|---|---|---|---|---|---|
| Level 1 | 0.438 | 0.750 | 1.000 | 1.000 | 1.000 | 1.000 |
| Smooth (Z = 0.01) | 0.437 | 0.749 | 0.998 | 1.000 | 1.000 | 1.000 |
| Measured (Z = 8) | 0.427 | 0.699 | 0.920 | 0.975 | 0.990 | 0.998 |

**Hanwell's stages** (`measured_knee` in the measurements). The bias point and small-signal gain don't move: the drain
sits far past the knee, at a = Vds/Vgt ≈ 50. Only the triode end of the transfer curve changes, where the drain bottoms
out:

| Stage | Bias drain, smooth → measured | Gain, smooth → measured | Largest difference in the transfer curve |
|---|---|---|---|
| V1 (Rd 39k, Rs 1.2k bypassed) | 22.6283 → 22.6283 V | −39.129 → −39.129 | 467.8 mV at +0.39 V in (drain 0.99 → 1.45 V) |
| V2a (Rd 100k, Rs 2.2k) | 16.9525 → 16.9525 V | −29.153 → −29.153 | 207.4 mV at +0.51 V in (drain 1.10 → 1.31 V) |
| cold clipper (Rd 68k, Rs 4.7k) | 24.7678 → 24.7678 V | −10.852 → −10.852 | 0.1 mV at +1.50 V in (drain 6.99 → 6.99 V) |

**Aliasing at the triode-knee drives** (below f0, dB re total, 2637 Hz at 384 kHz):

| Stage, drive | Level 1 | Smooth | Measured | Measured, fast path |
|---|---|---|---|---|
| V1 (Rd 39k, Rs 1.2k bypassed), 0.6 V peak | −89.1 | −90.8 | −117.5 | −117.5 |
| V2a (Rd 100k, Rs 2.2k), 0.7 V peak | −91.8 | −92.7 | −132.5 | −132.4 |
| cold clipper (Rd 68k, Rs 4.7k), 2 V peak | −95.2 | −100.0 | −147.3 | −147.3 |

At the drives where level 1's knee set the floor, the measured knee removes 27–47 dB of the folded energy. The fast path
gives the same result.

**Cost.** `FastParkerSkellern<j201::Measured>` uses the same fast path. Its knee table runs to `kneeEnd()` = 46 instead of
5, so a stage near the knee pays for the second lookup more often:

| Regime (chain, ns) | Level 1 | Smooth, fast | Measured, fast |
|---|---|---|---|
| saturated | 5.4 | 10.2 | 12.2 |
| knee | 8.9 | 21.3 | 21.1 |
| sweep | 3.9 | 11.8 | 14.7 |

**To A/B:**
- **Engine:** `FastParkerSkellern<j201::Measured>` (or `ParkerSkellern(j201::kMeasured)`) in place of the `Smooth` card.
- **Netlist:** `.model J201M` / `.subckt J201MX` in `hardware/spice/j201_ps.lib`, the same gate junctions as `J201X`.
- **Design scripts:** `j201_ps.ids_measured`.

The voicing changes only where a stage is driven into triode, by design. Each amp should A/B it there, with the same
card in the netlist.

## The fast path (`FastParkerSkellern<Card>`)

The exact model costs one exp, one log1p, two square roots and about six divides. In a Newton chain they run in
series: each evaluation took 10–25 times level 1's. The UH-20's first adoption ran 5× slower (its pair at 2553 ns per
oversampled sample against 190). `FastParkerSkellern<j201::Smooth>` computes the same device with none of those
operations on the way to Id, gm and gds.

**The card is a type.** `j201::Smooth` has constexpr members, so P = Q = 2 and MVST = 0 fold away, along with every
constant. `paramsOf<Card>()` gives the same card to the exact `ParkerSkellern`.

**One exact rewrite.** With r = Vgt / (XI (VBI − Vto)), Vsat = Vgt / (1 + r), rho = 1 + r and a = Vds / Vsat, the exact
current Beta Vsat² h (2 rho − h) equals

```
Id0 = S(u)² H(h, r),     S = sqrt(Beta P) Vgt,  P = (1 + 2r)/(1 + r)²,  H = h (1 + (1 − h)/(1 + 2r))
```

S² is the saturated current. H is exactly 0 at Vds = 0 and exactly 1 when saturated, so the branches below meet to
rounding and the source/drain swap stays C1.

**Two tables, built exactly in the constructor:**
- **The u table.** For each cell of 1/16 over u = (Vgs − Vto)/Vst in [−40, 40] it stores the cubic Hermite coefficients of
  S(u) and of q(u) = 1/sp(u), from exact values and slopes at both knots, in one 64-byte line. Hermite cells on exact
  slopes join C1. The error is under 4 × 10⁻⁸ of S and q, under 8.2 × 10⁻⁹ of S and 3.4 × 10⁻⁸ of q for u > −1. (Until
  2026-12-09 the cells were 1/8, with 16 times those errors; see "Errors a note reads as harmonics" below.) Since
  1/Vsat = q/Vst + 1/K exactly, the knee's argument a is a multiply-add: no divide. Above u = 40 the exact forms apply
  (Vgs > Vto + 2 V). Below u = −40 (Id < 10⁻⁴⁰ A) S bends to zero by a C1 quadratic.
- **The knee table.** It holds h(a) for the card's Z: every 1/64 for a < 4; from a = 4 on, in t = 1 / (sqrt(1 + Z) a)
  over (0, 1/(4 sqrt(1 + Z))] in 64 cells, where h = 2 / (sqrt((1 + t)² + Z t²) + sqrt((1 − t)² + Z t²)) is smooth (even
  in t) and exactly 1 at t = 0 (a = ∞): within 4 × 10⁻¹² for Z = 8, with no end (one divide for 1/a). `kneeEnd()` is
  still the first a (on a 1/4 grid from 4) past which 1 − h moves the current by under 5 × 10⁻⁷ (with r for Vgt up to
  1.2 V): a = 5 for Z = 0.01, 47 for Z = 10. A solver's early exit may treat the device as Id = S² (1 + Lambda Vds) there.
  (Until 2026-12-09 the knee ran every 1/4 to `kneeEnd()` and was set to 1 with zero slope from there, and the
  evaluation took that shortcut; see below.)

gm and gds are the exact derivatives of the function computed, from the tables' own slopes, so a Newton solver sees a
consistent Jacobian.

**Accuracy** (`tests/test_jfet.cpp`; `fast_path` in the measurements):

| | Fast vs exact |
|---|---|
| Id, wherever it exceeds 0.1% of IDSS (Vgs −1.6 to +0.5 V, Vds −2 to 30 V) | 6.2 × 10⁻⁸ (4.5 × 10⁻⁷ until 2026-12-09) |
| Id, worst absolute anywhere | 1.5 × 10⁻⁴% of IDSS |
| gm, relative (to \|gm\| + 0.1% IDSS/V) | 6.7 × 10⁻⁶ |
| Hanwell's three stages, DC transfer | ≤ 7.6 µV |
| Stage aliasing below f0, exact → fast (cold clipper 1 V; V1 0.6 V) | −247.6 → −209.6 dB; −90.8 → −90.8 dB |

The same holds for a Z = 10 card: within 6.2 × 10⁻⁸ (3.2 × 10⁻⁷ until 2026-12-09), with `kneeEnd` = 47. The cold clipper's −210 dB comes from the C1
joins between table cells (the exact model is smooth to the floor at −248 dB). It is still 96 dB under level 1's −114 dB.

**Errors a note reads as harmonics** (2026-12-09, from the UH-20's fidelity check). A table's interpolation error is
periodic in its cell, and a truncation or a C1 join is a corner: a note that sweeps the cells reads either as harmonics.
At a clean UH-20 (220 Hz, 0.4 V in, the speaker in double precision, the engine with the fast path against the same
engine with the exact model) the error sat 30 dB over the true products at 8–50 kHz (−128 against −159 dBV at
8–20 kHz). The knee's truncation at `kneeEnd()` (5 × 10⁻⁷ of the current, and its C1 join) was most of it; the 1/8 u
cells were the rest (3–7 dB over the true products once the knee ran on). With the knee in 1/a and 1/16 u cells, the
error is 15 dB or more under the true products in every band to 100 kHz at clean, crunch, lead and hot settings (23 dB at 8–20 kHz at clean, 15 dB at 50–100 kHz there). Cubic Hermite on exact
slopes is already exact to h⁴ (the five-point slopes a Catmull-Rom table needs for that are not needed here); only the
cell size and the truncation mattered.

**C1, tested.** Fine sweeps (2 µV steps) run across every switch: the table cells, u = ±40, the tail, a = 4,
`kneeEnd()` and Vds = 0. Between neighbours the current follows its trapezoidal slope to 2 × 10⁻¹⁴ of IDSS, and the slope
changes by at most about 2.6 Beta × the step: a curvature, not a jump.

**Cost**, in ns per evaluation with gm and gds (`rs_bench`; this machine was shared, so expect ±30%):
- **Chain** is the latency in a dependent chain, each evaluation's inputs nudged by the previous result, as in a Newton
  solve. It includes the chain loop's own cost (2.0 ns).
- **Throughput** is independent evaluations.

| Regime | Chain: level 1 | Chain: exact | Chain: fast | Fast ÷ level 1 | Throughput: level 1 / exact / fast |
|---|---|---|---|---|---|
| Saturated (Vgs −0.3 ± 0.1 V, Vds 15 ± 3 V) | 5.4 | 45.0 | 10.0 | 1.8× | 1.5 / 12.8 / 5.9 |
| Triode and knee (Vgs −0.1 ± 0.1 V, Vds 0.1–0.7 V) | 5.4 | 44.7 | 20.6 | 3.8× | 3.0 / 12.7 / 5.3 |
| Subthreshold (Vgs −0.9 ± 0.2 V) | 0.5 | 45.0 | 15.1 | 32.1× | 1.0 / 20.5 / 3.6 |
| A sweep through all of them | 2.4 | 42.0 | 11.8 | 4.9× | 1.1 / 18.2 / 7.2 |

What this means:
- **Saturated** (where a stage's operating point sits): one lookup and a few multiplies, 1.8× level 1 in a chain.
- **In the knee** (a stage driven into triode): a second, dependent lookup, about 3.8×.
- **Below threshold** level 1 returns zero at once, so any smooth model loses there by construction. The fast path costs
  what it costs saturated.

Against the exact model the fast path is 2–5× faster in a chain. The exact `ParkerSkellern` remains the reference that is
matched to ngspice. The fast path is tested against it. `saturationIntegral` costs 22 ns.

## Adopting it in the amps

The change is one device model, in the engine and the netlist together, so the SPICE agreement still holds. It is a sound
change near cutoff, by design, and needs the usual gates: goldens updated on purpose, the reference set, the sanity suite at
0 FAIL, `web_parity`.

**Common to all three amps:**

1. **The engine.** Replace the body of `jk::J201::id` (and `idd`, which returns gm and gds) with the fast path,
   `static const rootstock::dsp::FastParkerSkellern<rootstock::dsp::j201::Smooth> j;` and `j.id(vgs, vds)` /
   `j.eval(vgs, vds)` (`.id`, `.gm`, `.gds`). It holds its tables (about 92 kB), so construct it once: a `static const`
   in the kit, never per call. The signatures map one to one. The exact `ParkerSkellern(j201::kSmooth)` is the
   reference: use it for table builds and tests, where cost doesn't matter, or to A/B the fast path (they agree to
   3 × 10⁻⁷).
   - Drop the `vov <= 0 → 0` shortcut. Cutoff is no longer exactly zero. The current is under 7 fA below Vgs = −1.113 V,
     but any hard early-out puts a step back, so prefer none.
   - Drop the `vds <= 0 → 0` shortcut too. The model handles reverse Vds as SPICE does (C1). Level 1's `return 0` there was
     itself a kink at Vds = 0.
   - Keep the gate junction as it is: `ig`/`igd` (diffusion, plus recombination in the UH-20 and Rindu), `cj`, `cin`. The
     model changes only the channel.
2. **The netlist.** Include `hardware/spice/j201_ps.lib` in place of `j201.lib`, and use the subcircuit: `X1 d g s J201X`
   instead of `J1 d g s J201`. It reproduces level 1's gate junctions exactly: diffusion + recombination, Cgs0/Cgd0 with
   M = 0.3876 and the 1-ohm Rd/Rs. So the only change in SPICE is the channel, the same change as in the engine.

   The drop-in `.model J201` also works with unchanged `J` lines, with two differences from level 1:
   - its gate diode is diffusion only, as in Hanwell's `ig`;
   - its capacitances follow level 2's charge model, which can't reproduce level 1's Cgd(V).

   Use it for quick checks; the AC comparisons need `J201X`.
3. **Python design scripts** that use the level-1 helper (`hardware/spice/j201.py`): switch to
   `hardware/spice/j201_ps.py`. It has the same `ids`/`igs` names and is checked against ngspice in CI.
4. **Re-check the fits.** Each amp's stage voicings were fitted with level 1: Hanwell's Rd/Rs matches to the valve stages'
   curves, Rindu's `match_*.py`, and the UH-20's clip onset. Bias points move by at most 0.11% and gains by under 0.3% (the
   table above). The cutoff side of every transfer curve changes, so re-run each fit and confirm it still holds within its
   tolerance before re-tuning anything.
5. **Measure.** Masked aliasing (`alias_masked`) before and after, and only then the oversampling factor. Where the knee
   dominates (stages slammed into triode), the next step is Z, as a separate A/B.

**Hanwell** (`source/dsp/JFETKit.h`, table-based):
- `J201::id` (l.27-31) is the only level-1 code. Every stage table (`drainCurrent`, the CS/bypassed/follower/pair/coupled
  builds at l.166-413) calls it, so they follow on the next table build.
- `J201::ig` stays diffusion-only, matching the drop-in card. For netlist agreement, either use `J201X` and accept its
  recombination term (pA), or keep the drop-in `.model J201` and its level-2 capacitances.
- `hardware/netlist.py` (l.46 include, the `J…` lines at l.80-124) and `hardware/spice/j201.py` (`design.py`'s stage
  search) both change. Then re-run `design.py` and check that the `cand[...]` picks are the same, `verify/` (ac, tran,
  ranges, make_spice_golden), and `HanwellCircuit.h` regeneration (it must be byte-identical unless a pick moved).

Line numbers are from the branches as of 2026-11-28 (Hanwell `ranges`, UH-20 `ranges`, Rindu `v2.2`) and will drift.

**UH-20** (`source/dsp/JfetKit.h` and `UH20Engine.h`). The handoff lists every place:
- `jk::J201::id` / `idd` (l.155-172): replace as above.
- `CSStage::inputCapacitance` (l.353): `gm = 2 sqrt(Beta id)` is the square law's gm. Use `eval(vgs, vds).gm` at the operating
  point.
- `JStage::IMAX` (l.446) and the `imax` brackets (l.519): Beta Vto² still bounds the current at Vgs ≤ 0, since the smooth
  current there exceeds level 1's by at most 2.7 µA. Keep the 4x margin.
- `JStage::tickLin` (l.480-500): the early exit's `2 Beta (…)` is the square law's curvature. Use
  `saturationCurvatureBound()` (2.09 Beta), or 3.26 Beta for the full Hessian.
- `LongTailPair::side()` (l.546-567): the closed-form saturation branch (`q = Beta vov²`, its `didt`, `curv = 4 Beta c r`,
  `marg`) and the `vov <= 0` return are square law throughout. Replace the closed form with the Newton branch below it (l.562,
  which already calls `idd`), or re-derive it on Vgt.
- `jk::gateOff` early-outs concern the gate junction, which is unchanged. Any `vov <= 0` shortcut is not: see step 1.
- `buildQ3Table` (`UH20Engine.h` l.264-283) calls `idd` and follows automatically.
- Then regenerate `UH20Onset.inc` (`tools/uh20_onset.cpp`, `UH20_THREADS=4`, niced), re-run `clip_tune.py` and the Clip-knee
  unit test, and update the goldens on purpose.
- Netlist: `hardware/spice/j201.lib` users (`rhythm.py`, the `.cir` files, `verify/compare.py`, `run_v05r4.sh`) switch to
  `j201_ps.lib` / `J201X`. Then re-verify against a new SPICE baseline.

**Rindu** (`source/dsp/JfetKit.h` and `Rindu.h`):
- `jk::J201::id` / `idd` (l.135-151): replace as above. `facExact` / `FacTable` belong to the gate junction and are unchanged.
- `CSStage::inputCapacitance` (l.415): the square law's gm, as in the UH-20.
- `CSStage`'s small-step exit (l.460, `3 Beta (…) dI² < 1e-16` with `jfetInBound`): re-derive the constant from the smooth
  model's Hessian bound (3.26 Beta, against level 1's 3.24 Beta). It is the same order, so the exit stays cheap.
- `imax` (l.606): as in the UH-20.
- The power pair and stage solves in `Rindu.h` (l.595-638, 749) call `id`/`idd` and follow automatically.
- Netlist: `hardware/spice/rindu.cir.tmpl` and `drive.cir.tmpl` switch to `J201X`. Re-run `verify_rindu.py`,
  `verify_drive.py`, the `match_*.py` fits, and `hardware/spice/jfet_check.cpp` (its level-1 reference becomes this
  model's).

In phase 2 (`ROADMAP.md`, section 4) the amps' `jk::J201` moves into Rootstock anyway. The channel is now here, so that move
reduces to the gate-junction variants.

## Sources

- A. E. Parker and D. J. Skellern, "A Realistic Large-Signal MESFET Model for SPICE", *IEEE Transactions on Microwave Theory
  and Techniques* 45(9), 1563–1571, 1997. (Earlier: "An Improved FET Model for Computer Simulators", *IEEE Trans. CAD* 9(5),
  1990; "Improved MESFET Characterization for Analog Circuit Design and Analysis", GaAs IC Symposium, 1992.)
- ngspice User's Manual, JFET level 2 (Parker-Skellern); and the ngspice "PSFET" model documentation
  (ngspice.sourceforge.io/external-documents/models/psfet.pdf), whose equations `jfet.h` implements. Checked against
  ngspice-47's device to 2 × 10⁻¹².
- H. Shichman and D. A. Hodges, "Modeling and Simulation of Insulated-Gate Field-Effect Transistor Switching Circuits",
  *IEEE JSSC* 3(3), 285–289, 1968 (SPICE level 1).
- C. C. Enz, F. Krummenacher and E. A. Vittoz, "An Analytical MOS Transistor Model Valid in All Regions of Operation…",
  *Analog Integrated Circuits and Signal Processing* 8, 83–114, 1995 (the ln²(1 + e^(x/2)) interpolation).
- S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed., Wiley 2007, ch. 7 (JFET and MESFET; subthreshold
  conduction).
- Fairchild Semiconductor (onsemi), *J201/J202/MMBFJ201/MMBFJ202 N-Channel General Purpose Amplifier* datasheet, 1997.
