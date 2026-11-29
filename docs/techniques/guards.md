# Guards: bad input and diverging solvers

**Header:** `rootstock/dsp/guards.h` (`isFinite`, `sanitize`, `sanitizeBlock`, `flushDenormal`, `DivergenceGuard`)
**Measurements:** `tools/measure_guards.py` → `docs/measurements/guards.json`

## What it is

**Input sanitising.** A host, or an upstream plug-in, can hand an amp a NaN or an infinity. One such sample poisons every
filter state it reaches, forever.
- `sanitize(x, ceiling)` turns a non-finite value into 0 and clamps the rest to a ceiling.
- `sanitizeBlock` does a block, and counts the bad samples for diagnostics.
- `isFinite` tests the exponent bits directly, because `std::isfinite` may be folded away under `-ffast-math`.

**Divergence detection and reset.** `DivergenceGuard` watches an output, or a set of states, and acts when it is:
- non-finite: at once;
- beyond the largest physically possible magnitude (a rail, a speaker voltage) for `hold` consecutive samples.

When it acts, it calls the caller's reset, which must put the engine back to rest. It mutes for that sample and fades back
in over `fadeSeconds` with a smoothstep, so the recovery doesn't click. It counts its trips.

## Why we use it

These are circuit simulations with Newton solvers and stiff networks. A solver that fails in some unforeseen corner (an
automation jump, a denormal storm, a host's garbage input) must cost a short dropout, not a permanently silent or screaming
plug-in.

The UH-20 had both guards by round 5. Hanwell and Rindu had neither.

## Our measurements

A stateful stage (a one-pole after a tanh) is hit by a single NaN at 0.25 s:

| | Result |
|---|---|
| Unguarded | stays NaN forever |
| Guarded | all output finite; rejoins the clean render (within 1e-3 of its peak) 908 samples (18.9 ms) after the NaN: the 20 ms fade plus the stage's settling |

Cost per sample, thread CPU time:

| | Cost |
|---|---|
| `DivergenceGuard::check` | ≈ 0.6–0.8 ns |
| `sanitize` | ≈ 0.6–0.9 ns |

## How an amp adopts it

```cpp
in = rootstock::dsp::sanitize(in);                               // per host sample, before the input stage
y = guard.check(y, [&] { reset(); });                            // on the output, bound = the speaker rail
```

Put the guard on the host-rate output, not inside the oversampled loop. Set its bound from the circuit, for example the
LM3886's rails times the output scaling.

## Sources

- IEEE 754-2008 (binary64 and binary32 encodings: exponent all ones = Inf/NaN).
