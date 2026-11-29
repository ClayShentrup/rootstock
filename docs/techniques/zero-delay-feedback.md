# Zero-delay feedback

**Header:** `rootstock/dsp/zdf.h` (`solveLinearLoop`, `solveLoopLinearImplicit`, `solveLoopNewton`, `KMethodTable`,
`solveAdaaLoop`)
**Measurements:** `tools/measure_zdf.py` → `docs/measurements/zdf.json`

## What it is

A circuit's feedback loop has no delay: the output and the input it feeds back are the same instant. The easy discrete-time
version closes the loop through *last sample's* output. That one-sample delay is a phase lag of ω samples, and it grows with
frequency. It bends the response near the top of the band. It can also make a stable circuit ring or oscillate, as Hanwell's
Feedback did at 100k and lower before its Zobel.

Zero-delay feedback solves the loop's equation for the present sample instead.

## Why we use it

The audit found that the one-sample delay made even the 8x *reference* wrong at high frequencies:
- Rindu's Glass 10 was +2.9 dB at 18 kHz against 32x;
- Hanwell's Feedback 10 was +0.65 dB.

The UH-20's power section was +0.26 dB at 18 kHz before its delay-free solve.

## The math

Write the loop as `u = x + β y` and `y = g(u)`, where g is the stage, its states held for this sample. Then:

- **Linear stage** (`solveLinearLoop`). If `y = G u + S`, with G the stage's instantaneous gain and S its state-only part,
  the loop is `y = (G x + S) / (1 − β G)`. That is Zavalishin's instantaneous-response form, exact. A trapezoidal (TPT)
  one-pole has `G = g / (1 + g)` and `S = s / (1 + g)`.

- **Nonlinear stage, one step** (`solveLoopLinearImplicit`). Linearise g around a prediction y₀, usually last sample's
  output:

  ```
  y = y₀ − (y₀ − g(x + β y₀)) / (1 − β g'(u₀))
  ```

  This is one Newton step on `F(y) = y − g(x + βy)`, using the loop's instantaneous gain. It is a linearly-implicit, or
  Rosenbrock, step: exact for a linear stage, with second-order error otherwise. It costs two evaluations of the stage, and
  the stage commits its states once, with the final u.

- **Nonlinear stage, converged** (`solveLoopNewton`). The same, iterated to a tolerance, with a step limit (a trust region).
  This is the reference.

- **A feedback path around a tabulated stage** (`KMethodTable`), after Borin, De Poli and Rocchesso.
  - **The setup.** The loop is `u = p + K y`, `y = T(u)`. p is everything known this sample: the input and the linear
    network's states. K is the instantaneous coupling.
  - **When it can be solved.** If `1 − K T'(u) > 0` everywhere, the loop has exactly one solution for every p.
  - **What gets built.** The map `y = H(p)` is solved offline, by bracketed Newton on a grid, into a new table. At run time
    the whole loop costs one table read.
  - **What the build returns.** `build()` reports whether the loop was well posed over the range. Positive feedback with
    `K T' > 1` is flagged.
  - **ADAA.** H is a memoryless curve of p, so it takes ADAA like any other table (`TabulatedAdaa1` on `curve()`).

- **ADAA inside the loop** (`solveAdaaLoop`), after Holters.
  - **The problem.** First-order ADAA's output is f's mean over the step, which sits half a sample behind its input. In a
    loop that half sample is extra delay.
  - **Holters' observation.** For a nonlinearity feeding an integrator (a capacitor), the trapezoidal integrator's numerator
    `(f[n] + f[n−1]) / 2` is itself a half-sample estimate. Replacing it with the ADAA mean costs no extra delay.
  - **What the helper solves.** `u = p + K · mean(f; uPrev, u)` for u, by Newton. The mean's slope is
    `(f(u) − mean) / (u − uPrev)`, or `f'(mid) / 2` for near-equal inputs.
  - **What the caller does.** Feed the returned mean to the trapezoidal integrator in place of its average.
  - **What it covers.** One one-port nonlinearity at a time, the class Holters treats.

## Our measurements

**The linear loop.** A TPT low-pass at 6 kHz in a ×4 loop (closed-loop corner near 24 kHz). The table gives the error of
the one-sample-delay loop against the exact zero-delay one. The zero-delay loop itself matches the bilinear-transformed
analog loop to 0.001 dB.

| Rate | 1 kHz | 5 kHz | 10 kHz | 15 kHz | 18 kHz | 20 kHz |
|---|---|---|---|---|---|---|
| 48 kHz (1x) | +0.05 | +1.27 | +6.60 | +16.0 | +5.2 | +2.2 dB |
| 96 kHz (2x) | +0.02 | +0.53 | +2.18 | +5.1 | +7.4 | +8.8 dB |
| 384 kHz (8x) | +0.005 | +0.11 | +0.42 | +0.82 | +1.08 | +1.24 dB |

That is the audit's finding in miniature: even at 8x, a one-sample loop delay leaves about 1 dB at the top of the band in a
loop with this much gain.

**The nonlinear loop** (tanh ×4 into a 5 kHz low-pass, β = −0.8). Maximum error against Newton to convergence:

| Rate, tone | One-sample delay | One linearly-implicit step |
|---|---|---|
| 1x, 500 Hz | 0.038 | 0.0015 |
| 1x, 4 kHz | 0.31 | 0.062 |
| 8x, 500 Hz | 0.0047 | 0.0000029 |
| 8x, 4 kHz | 0.033 | 0.00021 |

At 8x one step is 160–1600x closer than the delay, for one extra evaluation of the stage. Newton itself converged in 4–5
iterations.

## Where it is used

- The UH-20's power section: the pair, the LM3886 coupling and the global feedback are solved together by a 2-D Newton with
  a trust region (round 5).
- Hanwell's power stage ("solved delay-free").
- Rindu's Glass loop is the audit's other candidate.

Prediction quality matters: the UH-20 extrapolates the tail voltage quadratically from three past samples.

## Sources

- G. Borin, G. De Poli, D. Rocchesso, "Elimination of delay-free loops in discrete-time models of nonlinear acoustic
  systems", *IEEE Trans. Speech and Audio Processing* 8(5), 597–605, 2000.
- V. Zavalishin, *The Art of VA Filter Design*, Native Instruments, rev. 2.1.2, 2020.
- M. Holters, "Antiderivative Antialiasing for Stateful Systems", Proc. DAFx-19, Birmingham, 2019; extended in *Applied
  Sciences* 10(1), 20, 2020. doi:10.3390/app10010020.
- H. H. Rosenbrock, "Some general implicit processes for the numerical solution of differential equations", *Computer J.*
  5(4), 1963 (linearly-implicit steps).
