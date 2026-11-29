# polyBLAMP (and polyBLEP) corrections

**Header:** `rootstock/dsp/polyblamp.h` (`CornerCorrector<P>`, `BlampClipper<P>`, `blamp::` residuals)
**Measurements:** `tools/measure_polyblamp.py` → `docs/measurements/polyblamp.json`

## What it is

A hard clamp puts a **corner**, a jump in slope, into the signal at some instant *between* samples. A switch that changes a
network's topology does the same. Sampling a corner aliases with the corner's slope change, falling about 12 dB per octave.

The band-limited ramp (BLAMP) method of Esqueda, Välimäki and Bilbao corrects it in two steps:
1. Find where the corner is, and how much the slope changed.
2. Add to the samples around it the difference between a band-limited ramp and the trivial one, scaled by that slope change.

The polynomial versions use B-spline kernels, so the correction touches only 2 or 4 samples. A jump in *value* (a step) is
handled the same way with the band-limited step: polyBLEP.

## Why we use it

Some of the amps' nonlinearities really are corners: the op-amp and LM3886 rails, Hanwell's return buffer at ±13.5 V and its
LM3886 topology switch. The audit found those kinks dominate Hanwell's aliasing. ADAA needs a memoryless curve to integrate.
polyBLAMP only needs the corner's time and slope change, so it can correct a signal *downstream* of the switch.

## The math

With u = (sample time − corner time) in samples, the band-limited ramp is the ramp convolved with the B-spline kernel. That is
the kernel's second antiderivative. For the B-splines this is a truncated-power sum, so Rootstock evaluates it exactly:

```
2-point (linear B-spline, support ±1):   ramp(u) = [ (u+1)+³ − 2 u+³ + (u−1)+³ ] / 6
4-point (cubic B-spline, support ±2):    ramp(u) = [ (u+2)+⁵ − 4(u+1)+⁵ + 6 u+⁵ − 4(u−1)+⁵ + (u−2)+⁵ ] / 120
residual R(u) = ramp(u) − max(u, 0)                       (zero for |u| ≥ P/2)
```

The 2-point residual is (1 − |u|)³ / 6. That is the published polyBLAMP: d³/6 after the corner and
1/6 − d/2 + d²/2 − d³/6 before it, with d the fractional position. The step versions are the first antiderivatives.

A corner with slope change Δs, at time t between samples n−1 and n, adds Δs · R(i − t) to samples i = n−P/2 … n+P/2−1. Some
of those samples lie in the future, so the output is delayed by `kLatency = P/2 + 1` samples. The extra one lets slopes be
measured after the corner.

**Hard clipper.** `BlampClipper` finds each threshold crossing by linear interpolation. With μ = x[n] − x[n−1]:
- entering the clip changes the slope by −μ;
- leaving it changes the slope by +μ.

A rail-to-rail swing within one sample gives two corners. Esqueda et al. refine the crossing with polynomial interpolation;
at the amps' oversampled rates, linear interpolation is accurate to O(h²).

**A clamp that switches a network (ours).** `CornerCorrector` is the general form. It corrects *any* signal at corners the
caller reports, with three ways to supply them:
- **`addCorner(d, dSlope)`:** the slope change is known. Downstream of a switch it is the clamp node's slope change times the
  instantaneous gain from that node to the corrected signal: the `D` term of the network between them.
- **`addCornerAuto(d)`:** the slope change is measured from the corrected signal itself, after the corner minus before it.
  This is valid where the signal follows the switch instantly, as with a gain that changes with the topology. Where the
  network after the switch has memory, its own response smears the kink over several samples and the measured change
  over-corrects. Use the instantaneous gain there instead.
- **`addCornerFit()`:** both the time and the slope change are fitted. The corner is where the line through the two samples
  before it meets the line through the two after it. Use it when the solver reports only which regime it is in, not when it
  switched.

`addStep(d, height)` is the polyBLEP equivalent for a jump. Inside a feedback loop the correction's latency would add loop
delay, so correct an output tap, not the loop's own path.

## Our measurements (host rate 48 kHz)

**A hard clipper.** Aliasing is the share off the harmonic series; in brackets, the share below the fundamental.

| Input | Trivial | polyBLAMP-2 | polyBLAMP-4 | ADAA | Trivial at 2x | at 4x | at 8x |
|---|---|---|---|---|---|---|---|
| 335 Hz ×4 | −55.6 (−74.8) | −68.8 (−117.3) | −79.0 (−113.8) | −63.1 (−141.2) | −69.9 | −81.3 | −86.2 |
| 2.1 kHz ×4 | −33.3 (−48.5) | −52.0 (−63.2) | −51.4 (−59.9) | −43.9 (−79.2) | −47.0 | −59.0 | −71.6 |
| 2.1 kHz ×16 | −18.6 (−31.2) | −32.8 (−64.9) | −43.1 (−61.8) | −26.9 (−70.1) | −35.7 | −47.3 | −57.7 |
| 4.8 kHz ×4 | −15.5 (−28.5) | −22.9 (−40.2) | −27.5 (−37.2) | −20.5 (−55.4) | −23.0 | −23.3 | −23.3 |

The oversampled columns at 4.8 kHz include the harmonics the decimator removes; the bracketed values are the fair
comparison there.

Two findings:
- At the host rate polyBLAMP-2 is worth about a 2x–4x oversampling of the clipper, for about 1–2.5 ns per sample.
- 4-point is better in total but not below the fundamental, matching Esqueda et al.'s high-frequency advantage.

**Downstream corrections** (unit tests; aliasing below the fundamental, or total):

| Case | Uncorrected | Corrected |
|---|---|---|
| Clamp into a one-pole network, corrected on the network's output with `addCorner(d, b0 · Δs)` | −56.9 dB | −68.8 dB |
| A topology switch (gain 1 → 0.25), explicit | −40.9 dB | −51.2 dB |
| The same, measured (`addCornerAuto`) | | −53.1 dB |
| The same, fitted (`addCornerFit`) | | −51.7 dB |

## Limits (found on the UH-20)

A solved feedback loop that slams rail to rail *within one sample* is outside what an output-side correction can fix. The
edge's shape there comes from the loop's own dynamics. See `aliasing-in-feedback-solves.md`.

## Where it is used

- Hanwell: the return buffer's ±13.5 V clamp and the LM3886 topology switch (the audit's item 3).
- Any op-amp or power-amp rail.

## Sources

- F. Esqueda, V. Välimäki, S. Bilbao, "Rounding Corners with BLAMP", Proc. DAFx-16, Brno, 121–128, 2016.
- F. Esqueda, S. Bilbao, V. Välimäki, "Aliasing Reduction in Clipped Signals", *IEEE Trans. Signal Processing* 64(20),
  5255–5267, 2016. doi:10.1109/TSP.2016.2585091.
- V. Välimäki, J. Pekonen, J. Nam, "Perceptually informed synthesis of bandlimited classical waveforms using integrated
  polynomial interpolation", *J. Acoust. Soc. Am.* 131(1), 2012 (polyBLEP from B-splines).
