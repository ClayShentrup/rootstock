# Antiderivative antialiasing (ADAA)

**Header:** `rootstock/dsp/adaa.h` (`Adaa1<Curve>`, `TabulatedCurve`, `TabulatedAdaa1`; curves `TanhCurve`, `HardClipCurve`,
`RationalCurve`, `AlgebraicCurve`, `CubicCurve`, `Scaled<>`)
**Measurements:** `tools/measure_adaa.py` → `docs/measurements/adaa.json`

## What it is

A memoryless nonlinearity y = f(x), sampled trivially, takes the input's samples one at a time. First-order ADAA instead
outputs the *mean of f over the segment the input just travelled*:

```
y[n] = (F(x[n]) − F(x[n−1])) / (x[n] − x[n−1]),     F' = f
```

That is the continuous-time output of f, driven by the linearly interpolated input, and averaged over one sample. In other
words, the nonlinearity's output is convolved with a one-sample box before sampling. The box's frequency response is a sinc
with nulls at multiples of the sample rate, so the aliases that land near DC and at low frequencies are suppressed most.

These are the unmasked ones: below and between the harmonics of a note. Parker, Zavalishin and Le Bihan introduced it.
Bilbao, Esqueda, Parker and Välimäki gave the antiderivative formulation and the higher orders.

## Why we use it

ADAA is cheap: one antiderivative evaluation and a divide. At the amps' 8x it removes much of what oversampling leaves near
the harmonics. The audit ranked:
- tabulated stages with ADAA, for the UH-20's Q1 and Q3: exact solves, 15–20% CPU saved;
- ADAA on Hanwell's power stages.

Rindu already used it on V1, the Top Boost stage, the pedal and the limiter, with 3–18 dB less aliasing.

## The math, and our implementation choices

**Closed forms.** Each curve supplies f, F and f′. Two need care:
- **tanh:** F = log cosh x, written as `|x| + log1p(exp(−2|x|)) − log 2`, so it can't overflow. Its value at x = 800 is
  checked.
- **Hard clip:** F is ½x² inside the rails and |x| − ½ outside.

`Scaled<Curve>{in, out}` gives `out · f(x / in)`, with antiderivative `out · in · F(x / in)`, for knees at circuit voltages.

**Near-equal inputs.** The divided difference cancels catastrophically as x[n] − x[n−1] → 0. Below a threshold Rootstock
uses f at the midpoint instead, which is exact to O(Δx²). The threshold scales with |x| because F grows like |x|. Tested
against 8-point Gauss–Legendre means:
- the near-equal error is under 1e-9 for Δx from 1e-15 to 1e-3;
- on a slow ramp, under 1e-12.

**Tables (our method).** A circuit's transfer curve, solved or measured, is tabulated on a uniform grid and interpolated
linearly. Its antiderivative is then piecewise quadratic and is integrated *exactly*: the trapezoid rule is exact for a
linear interpolant. `TabulatedCurve::mean(a, b)` avoids the cancellation entirely instead of switching formulas:
- **Within one cell** the interpolant is linear, so its mean is exactly its value at the midpoint.
- **Across cells** the mean is the length-weighted mix of the two partial cells' midpoint values, plus the prefix-sum
  difference over the whole cells between.

There is no F(b) − F(a) of large numbers, and no threshold. Against an independent long-double evaluation, the error across
a cell boundary is under 1e-14 for gaps from 1e-16 to 1e-4.

**Ends.** Beyond the table the curve either holds its end values (`Ends::Hold`) or continues with its end slopes
(`Ends::Extend`). The antiderivative follows suit.

**NaN and range safety.** The cell index is taken only strictly inside the table (0 < u < n − 1, by negated comparisons,
so a NaN u falls to the low branch), and there a NaN input is returned as NaN. No input — NaN, ±Inf, 1e300, or a degenerate
xmin = xmax table — casts out of `int` range or indexes outside the samples, and a NaN *propagates*: it reaches the
output, where a divergence guard (`guards.md`) sees it and resets. Mapping it to a finite value instead (an earlier draft
read NaN as xmin) would pin a stuck upstream state at f(xmin), finite and in bounds, so the guard never trips and the amp
silently goes to DC. Before the guard, `(int)NaN` was undefined behaviour: on arm64 the test binary died with SIGBUS, and
UBSan (`-fsanitize=float-cast-overflow`, now in the CI Sanitize job) flagged `f` and `mean`'s cell lookup. Infinities take
the end branches and give whatever the arithmetic gives: under `Ends::Hold` f(±Inf) is the end value but a mean with an
infinite end is NaN; under `Ends::Extend` f(±Inf) is ±Inf, or NaN where the end slope is 0. `KMethodTable::y`/`u` read
through the same table and `CubicCurve::f` now passes NaN too (it gave −2/3). Same cost as before on in-range input (the
guard is in the cold branch). Tested in `tests/test_adaa.cpp` (`nanAndRange`) and `tests/test_zdf.cpp` (`kMethod`).

**The costs.**
- **Half-sample delay.** First-order ADAA delays the signal by half a sample. Outside a feedback loop that doesn't matter.
  Inside one it does; see `zero-delay-feedback.md`.
- **Droop.** For a nearly linear signal ADAA is a two-tap average: −20 log10|cos(ω/2)|. Measured at the host rate (48 kHz):

  | Frequency | Droop |
  |---|---|
  | 5 kHz | −0.47 dB |
  | 10 kHz | −2.0 dB |
  | 15 kHz | −5.1 dB |
  | 20 kHz | −11.7 dB |

  So ADAA belongs at the oversampled rate. At 8x (384 kHz) the 20 kHz droop is −0.12 dB.

## Our measurements (host rate 48 kHz, so the effect is visible; at 8x everything is lower)

Aliasing is the share of power off the harmonic series. In brackets is the share below the fundamental.

| Signal | Trivial | ADAA (closed form) | ADAA (4097-point table) |
|---|---|---|---|
| tanh ×10, 2.1 kHz | −25.0 (−42.0) dB | −32.0 (−78.7) dB | −32.0 (−78.7) dB |
| tanh ×30, 2.1 kHz | −17.7 (−29.7) dB | −26.5 (−68.8) dB | −26.5 (−68.8) dB |
| tanh ×30, 335 Hz | −46.4 (−85.4) dB | −51.5 (−158.3) dB | −51.5 (−158.3) dB |
| hard clip ×3, 2.1 kHz | −32.6 (−47.8) dB | −40.1 (−90.9) dB | — |
| hard clip ×10, 4.8 kHz | −11.9 (−20.7) dB | −18.0 (−42.6) dB | — |

The pattern holds everywhere:
- **Total aliasing** drops 5–9 dB.
- **The aliasing below the fundamental**, where nothing masks it, drops 30–70 dB.
- **The table** matches the closed form to 0.1 dB.

Cost per sample on this machine (thread CPU time, noisy):

| | Cost |
|---|---|
| tanh | 3–6 ns |
| ADAA tanh | 5–7 ns |
| table ADAA | 3–6 ns |

## Where it is used

| Amp | Stages |
|---|---|
| Hanwell | the phase inverter and power-character stages (cubic-cell prefix integrals) |
| Rindu | V1, the Top Boost stage, the pedal, the limiter, the power pair's gates, the Clip LEDs |
| UH-20 | Q1 and Q3: proposed by the audit, still to do. The power-section study finds the preamp's clipping is the next floor once the pair is fixed. |

Phase 2 consolidates the amps' two table-ADAA implementations (Hanwell's cubic cells, Rindu's `cellInt`).

## Sources

- J. Parker, V. Zavalishin, E. Le Bihan, "Reducing the aliasing of nonlinear waveshaping using continuous-time convolution",
  Proc. DAFx-16, Brno, 2016.
- S. Bilbao, F. Esqueda, J. D. Parker, V. Välimäki, "Antiderivative Antialiasing for Memoryless Nonlinearities", *IEEE Signal
  Processing Letters* 24(7), 1049–1053, 2017.
