# Antialiasing a nonlinearity inside an implicit feedback solve (our study)

**Status:** our method, from a prototype on a copy of the UH-20 engine (2026-11-28). The engine was the `ranges` branch
at 25792ff, with the build flags `UH20_HB`, `UH20_PR` and `UH20_BLAMP`. The patch and harness are kept with the UH-20's work,
not in this repo.

## The problem

At Volume, Treble and Presence 10 with Bright on, the UH-20's aliasing comes from its power section:
- a J201 long-tailed pair;
- the LM3886 coupling;
- the global feedback.

All three are solved together, delay-free, by a 2-D Newton in the tail voltage and side 2's current. The suite measured:

| Setting | Aliasing (input 0.3 / 0.5) |
|---|---|
| Master 5 | −61 / −58 dB with Butter8 (−76 / −62 with the half-bands) |
| Master 10 | −40 / −38 dB |

The suite's limits are −50 at 0.3 and −45 at 0.5. Gate conduction isn't the cause. First-order ADAA and polyBLAMP don't drop
in, because there is no memoryless curve to integrate and no single clamp.

## What the probe showed

We traced the internal nodes at the inner rate (384 kHz):

| Node | In-band aliasing, Master 10 | Master 5 |
|---|---|---|
| The pair's input (preamp out, gate 1) | −59.4 dB | −59.4 dB |
| The tail node | −40.3 dB | −58.1 dB |
| The pair's drain and the speaker | −37.9 dB | −62.4 dB |

At Master 10:
- **The pair works as a comparator.** One side is cut off 99.8% of the time. The gate-1 edge, a clipped preamp square,
  crosses the switching region in under one inner sample.
- **So the output edge is shorter than a sample.** The drain steps, then settles with the compensation pole, at a decay of
  about 0.43 per sample. That is step-class aliasing: it folds at 192 kHz and falls only 12–14 dB per doubling of the power
  section's rate.

## What we tried

The grid was:
- Volume 8 and 10;
- Master 5, 7, 8.5 and 10;
- input 0.2, 0.3 and 0.5;
- 880 and 1318 Hz;
- Treble and Presence 10, Bright on, cab on (48 points).

Two measures:
- **"Suite"** is the sanity suite's off-harmonic share (`harmonic_shares`).
- **"AMR"** is our provisional masking measure: the worst critical band's off-harmonic energy against the masking threshold
  the harmonics cast there (Schroeder spreading, Johnston's tonal offset, the threshold in quiet), with the output at 90 dB
  SPL. Under 0 dB is masked.

CPU is user time per 10 s of audio, as a share of one Apple Silicon core.

| Variant | Suite worst (≤0.3 / 0.5) | AMR worst | Points AMR > 0 | CPU |
|---|---|---|---|---|
| Original: 8x, Butter8 | −39.5 / −37.9 | +32.9 | 40/48 | 20.3% |
| 8x, Rootstock half-bands | −39.5 / −37.9 | +33.0 | 23/48 | 19.7% |
| 4x, half-bands | −32.3 / −30.8 | +41.2 | 29/48 | 13.9% |
| **8x + power section at 2x** | **−50.7 / −45.3** | +19.1 | 11/48 | **29.6%** |
| **8x + power section at 4x** | **−64.8 / −54.9** | +12.0 | 10/48 | **51.4%** |
| 8x + power section at 8x | −64.8 / −58.4 | +10.4 (at Master 5) | 9/48 | 91.6% |
| 16x everything | −52.1 / −44.5 | +25.4 | 7/48 | 32.7% |
| 4x + power section at 4x | −50.8 / −46.0 | +21.7 | 21/48 | 26.5% |
| 4x + power section at 8x | −54.8 / −48.0 | +20.6 | 19/48 | 45.8% |
| 8x + polyBLAMP at fitted corners on the output | −40.0 / −38.0 | +30.7 | — | ≈20% |
| 8x + polyBLAMP at the virtual clipper's rail crossings | −41.2 / −41.2 | +30.6 | 27/48 | ≈20% |
| 8x + polyBLEP at the gate-1 = gate-2 crossing, through the pole | −38.0 / −41.7 | +25.9 | — | ≈20% |

In the "virtual clipper" variant the corners sit where closed-loop gain × gate 1 crosses a rail.

## What works, and why the others don't

1. **An oversampling region around the power section alone (recommended).**
   - The pair, the coupling, the LM3886, the feedback network, the speaker and the supply run at PR times the inner rate.
     Their networks and supply constants are built at fs × PR.
   - The pair's input goes through a Rootstock `Upsampler(PR)`. The speaker voltage comes back through a `Downsampler(PR)`
     before the cab.
   - Both resamplers sit **outside** the loop, so the solve keeps zero delay.
   - 2x passes the suite for +50% CPU; 4x has about 10 dB of margin for 2.5x CPU.
   - It is general: it needs nothing from the solver but its rate.
2. **A preamp at 4x is worse, even with half-bands.** The preamp still needs 8x.
3. **Corrections on the output tap don't reach it.**
   - The corrections we tried were polyBLAMP and polyBLEP, with fitted, virtual-clipper or balance-crossing times, and shaped
     by the open-loop pole. At best they gained 4–8 dB at 0.5 and nothing at 0.3, whatever the kernel or pole.
   - The reason: the switching edge's shape is set *inside* the loop, by the tail node, the compensation capacitor and the
     feedback. A residual added outside can't match the true band-limited edge.
   - polyBLAMP remains the right tool for a clamp or switch whose downstream response is instantaneous or known (see
     `polyblamp.md`).
4. **Holters' stateful ADAA isn't prototyped.**
   - It applies to one one-port nonlinearity feeding an integrator, here the compensation capacitor. The pair is two sides and
     a tail inside a 2-D Newton.
   - Using it means reformulating the pair with a tabulated steering current against the differential input, then
     `solveAdaaLoop`.
   - That is a research step, not a drop-in. The solver already takes 2.1–2.8 iterations per call, so a cheaper "fully
     steered" path would win little.
5. **The next floor is the preamp.** With the power section at 8x the worst point moves to Master 5. The preamp's own
   aliasing is −59 dB in-band at 384 kHz, independent of Master: Q3 and its follower's soft rail, clipping square. The audit's
   item 4 (tabulate Q1 and Q3, then ADAA) is what reaches the masking criterion next.

6. **Quadrature ADAA on one stage of a cascade doesn't reach it (Rindu 2.2).**
   - **The idea:** average a stage's implicit solve over each sample step, along the inputs' straight path, by
     quadrature. It is the continuous-time box convolution that ADAA computes in closed form, done numerically for a
     multi-input solve with no antiderivative.
   - **Tried on:** Rindu's phase inverter, a J201 long-tailed pair inside the Glass feedback loop, the stage whose tail
     switching makes the hot-corner aliasing. Two rules:
     - Simpson: the last sample's solve, one extra solve at the step's midpoint and this sample's, weighted (1, 4, 1)/6;
     - three-point Gauss-Legendre inside the step: three extra solves, each warm-started from this sample's solution.
   - **Measured:** a 2637 Hz tone at 0.5 full scale, Volume 10, amp() at 384 kHz. The figure is the worst line below f0 at
     the speaker, re the fundamental.

     | Variant | Speaker, worst line below f0 | Engine instructions per 48 kHz sample |
     |---|---|---|
     | plain solve | −82.3 dB | 27.7k |
     | Simpson (+1 solve) | −83.8 dB | 33.4k (+21%) |
     | Gauss, 3 points (+3 solves) | −84.0 dB | 44.1k (+60%) |

   - **Why so little:** once the phase inverter is smoothed, the speaker's worst line (1002 Hz, the 146th harmonic folding
     at 384 kHz) is made downstream, by the power pair and its limiter (−79 dB re f0 at the limiter, against −78 at the
     inverter's drains). Each stage of the cascade re-distorts its input at the sample rate, so antialiasing one stage
     leaves the next to fold its own harmonics. The averaging also lags the loop by half a sample, which needs the same
     compensation as an in-loop ADAA.
   - **What did work:** raising the rate of the whole cascade. At 16x everywhere Rindu's Volume 10 corner went from
     +12 to −6 dB over its masked threshold, for about 1.85x the engine's CPU. The oversampling region of item 1, around
     everything inside the loop, is the cheaper form of the same.
   - Quadrature may still suit a single dominant stage with no nonlinear stage after it.

## How to apply (any amp)

- **Find where the aliasing is made.** Probe each node's in-band aliasing at the inner rate. Gate conduction, the pair and the
  preamp's clippers are separate suspects, so don't assume.
- **Memoryless curve:** tabulate it and use ADAA.
- **Clamp with an instantaneous downstream:** polyBLAMP.
- **Switching inside an implicit loop:** an oversampling region around the loop, resampled outside it. Antialiasing one
  stage of a nonlinear cascade (ADAA, or quadrature over the step) leaves the next stages to fold (item 6).
- **Present any remaining CPU/quality trade-off as a region with numbers,** never a point exception.
- Hanwell's LM3886 topology switch sits inside its feedback loop too, and is the same case as the UH-20's pair.
