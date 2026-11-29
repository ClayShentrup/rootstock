# Knob laws and parameter glide

**Header:** `rootstock/dsp/knobs.h` (`AudioTaper`, `reverseLog`, `CustomTaper<N>`, `linearTaper`, `Glide`)
**Measurements:** `tools/measure_knobs.py` → `docs/measurements/knobs.json`

## What it is

A pot's law maps knob travel to the wiper's position. Audio ("log") pots are specified by a fixed point, such as 10% of the
resistance at half travel.

The common approximation draws two straight lines through that point. The result has a 9:1 slope jump at half travel: one
knob number does far more than its neighbours.

Rootstock's laws are smooth (at least C¹) everywhere:
- **`AudioTaper(xm, ym)`** is the exponential law `(b^x − 1) / (b − 1)` through (0, 0), (xm, ym) and (1, 1). b is solved
  once, in the constructor. 10% at half travel gives b = 81 exactly.
  - ym < xm is an audio taper.
  - ym > xm is the reverse.
  - ym = xm is linear.
- **`reverseLog(t, x)`** is `1 − t(1 − x)`.
- **`CustomTaper<N>`** passes through N fixed points with a monotone cubic Hermite (Fritsch–Carlson). It suits a measured pot,
  or a law that puts chosen values at chosen knob numbers. It is C¹ with no overshoot, and stays flat on a plateau.

**Glide.** `Glide` moves a parameter toward its target every sample, in one of two ways:
- **One-pole:** exponential, with a time constant.
- **Linear:** a fixed ramp time.

While moving, `rebuildDue()` turns true every `cadence` samples, and once more on arrival. Networks that depend on the value
are rebuilt then: at a bounded rate, not on every sample. That is how a turned pot behaves (it passes through its travel),
and it keeps a jump of Master or Clip from clicking.

## Why we use it

Every knob must have a clearly audible effect spread across its whole travel. The checks:
- tone knobs ≥ 5 dB of range;
- no quarter of travel under 1 dB;
- no quarter carrying more than about 60% of the effect.

A kinked law fails those by construction.

Hanwell's 1.2 used the two-segment law. It had a one-unit cliff from 5 to 6 on every audio-taper knob, and was replaced by a
smooth law.

## Our measurements

The smooth law against the two-segment law, both with 10% at half travel:

| Knob number | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|
| Smooth | 0.0069 | 0.0176 | 0.0342 | 0.0600 | 0.100 | 0.162 | 0.258 | 0.408 | 0.640 |
| Two-segment | 0.020 | 0.040 | 0.060 | 0.080 | 0.100 | 0.280 | 0.460 | 0.640 | 0.820 |

Each 1 in 10 of travel on the smooth law is 4.2–4.4 dB around the middle. On the two-segment law it is 1.9 dB from 4 to 5 and
8.9 dB from 5 to 6.

**The worst slope ratio between neighbouring 0.1% steps** of travel:

| Law | Ratio |
|---|---|
| Smooth | 1.0044 |
| Two-segment | 9.0 |

**Level change per quarter of travel**, as a volume pot from 1%:

| Law | Quarters |
|---|---|
| Smooth | 33.0 / 12.0 / 10.2 / 9.8 dB |
| Two-segment | 28.0 / 6.0 / 14.8 / 5.2 dB |

**Glide**, with a 10 ms time constant and a rebuild every 32 samples at 48 kHz:

| Mode | Behaviour |
|---|---|
| One-pole | 63.2% of the move after 10 ms; settled to 1e-6 after 6298 samples; 198 rebuilds |
| Linear, 10 ms ramp | exactly there after 480 samples; 16 rebuilds |

## Where it is used

The three amps' laws differ today:

| Amp | Law |
|---|---|
| Hanwell | a piecewise quadratic |
| UH-20, Rindu | (81^x − 1) / 80, which is `AudioTaper(0.5, 0.1)` |

Their glides differ too:

| Amp | Glide |
|---|---|
| Hanwell | linear 30 ms, every 16 samples |
| UH-20 | one-pole 10 ms, every 32 |
| Rindu | 1 ms steps |

Phase 2 moves them onto these classes, bit-identically; see ROADMAP.md.

Knob *laws* tuned to a reference circuit, for audibility, stay in each amp: see `reference-derived-limits.md`.

## Sources

- F. N. Fritsch, R. E. Carlson, "Monotone Piecewise Cubic Interpolation", *SIAM J. Numer. Anal.* 17(2), 238–246, 1980.
- Pot manufacturers' taper definitions, e.g. Alps Alpine's "15A" / "10% at 50%" audio curve.
