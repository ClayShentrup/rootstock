# Oversampling with polyphase IIR half-bands

**Header:** `rootstock/dsp/oversampling.h` (`Upsampler`, `Downsampler`, `Oversampler`, `designHalfband`)
**Design script:** `tools/design_halfband.py` → `rootstock/dsp/halfband_designs.h`
**Measurements:** `tools/measure_oversampling.py` → `docs/measurements/oversampling.json`

## What it is

A nonlinear circuit makes harmonics well past the host's Nyquist frequency. Run at the host rate, they fold back into the
audio band as aliasing: inharmonic tones that move against the note.

The standard remedy has three steps:
1. Run the circuit at a multiple of the host rate.
2. Low-pass what it produces.
3. Keep every Nth sample.

The decimating low-pass decides how much of the folded energy gets through. Kahles, Esqueda and Välimäki compared filter
choices for exactly this (hard clipping at 8x oversampling). They found the decimation filter, not the interpolator, is what
matters for the result.

Rootstock does each factor of two with one **half-band** filter, and cascades them for 4x, 8x and 16x. Each half-band is the
power-complementary elliptic design:

```
H(z) = 1/2 [ A0(z^2) + z^-1 A1(z^2) ],    Ab(z) = prod_i (a_i + z^-1) / (1 + a_i z^-1)
```

Each branch is a chain of first-order allpass sections in z^2. In polyphase form the two branches run at the *low* rate:
- **Upsampling:** one input sample feeds both branches, and their outputs are the two output samples.
- **Downsampling:** the even and odd input samples feed one branch each, and the output is their mean.

Each section costs one multiply per low-rate sample: `y = a (x - y1) + x1`. This structure is due to Valenzuela and
Constantinides (1983) and is also the one Laurent de Soras' HIIR library uses. Rootstock's implementation and design script
were written from the published mathematics. They are not derived from HIIR's code.

## Why we use it

The amps used an 8th-order Butterworth at 19 kHz (`Butter8`) for both directions. The audit measured the aliasing floor it
left: with the cab off, −35 to −43 dB, even at 16–32x.

The measurement below shows why. At 48 kHz, energy just above Nyquist folds onto 0–20 kHz only 27.6 dB down, and at 44.1 kHz
only 17 dB down. The same filter also takes 10.4 dB off the top of the audio band at 20 kHz (5.2 dB each way). That is
audible: blind listening tests on these amps showed that top-octave differences of about 1 dB are heard.

## The design (ours)

**Edges.** For a half-band the passband edge `wp` and the stopband edge `ws = pi - wp` are mirror images about a quarter of
the high rate. The response there is always −3.01 dB. The selectivity is `k = tan^2(wp / 2)`.

**Order and attenuation.** For an odd order N, with q the elliptic nome of k, the discrimination factor is
`k1 ≈ 4 q^(N/2)` and the stopband attenuation is `A = 10 log10((1 + k1) / k1)`. Power complementarity forces the passband
deviation to about `k1^2 / 2`, which is negligible: 3.4e-10 dB for the standard design.

**Coefficients:**

```
w_i = 2 q^(1/4) Σ_m (-1)^m q^(m(m+1)) sin((2m+1) π i / N)  /  (1 + 2 Σ_{m≥1} (-1)^m q^(m²) cos(2 m π i / N))
x_i = sqrt((1 - w_i² k)(1 - w_i² / k)) / (1 + w_i²),     a_i = (1 - x_i) / (1 + x_i)
```

The coefficients alternate between the two branches.

**Choosing the order.** The script takes the smallest odd N whose response, evaluated on a dense grid, meets the target. It
does not trust the closed-form estimate on its own.

**The cascade.** Stage j runs between 2^(j−1)·fs and 2^j·fs. It must keep 0–20 kHz and remove what would fold onto it: the
content within 20 kHz of the low rate 2^(j−1)·fs. So its stopband starts at 2^(j−1)·fs − 20 kHz, and its transition width is
`tw_j = (2^(j−1) fs − 40 kHz) / (2^j fs)`. The constants are designed at fs = 44.1 kHz, the worst common case:

| Stage | tw |
|---|---|
| 2x | 0.0465 |
| 4x | 0.273 |
| 8x | 0.387 |
| 16x | 0.443 |

The designs are normalised, so at 48 kHz and up the same filters are flat further out. Only the first stage is steep; the
later ones need two to four coefficients.

**Why "above the folding point" means "folding onto the audio band".** A half-band is −3 dB at exactly fs/2. So the useful
target is that everything that *would land on 0–20 kHz* is attenuated. That is the band within 20 kHz of every multiple of
fs. What lands between 20 kHz and fs/2 is inaudible.

**Three presets.** The run-time designer `designHalfband(attDb, tw)` is the same math in C++, using the AGM for the nome. A
unit test checks that it reproduces the generated constants to 1e-12. Any other target or rate can be designed in
`prepare()` without allocating.

| Preset | Target | Coefficients per stage (2x/4x/8x/16x) | Measured stopband per stage (dB) |
|---|---|---|---|
| `fast` | 70 dB | 6 / 3 / 2 / 1 | 78.2 / 96.1 / 98.5 / 75.0 |
| `standard` (default) | 100 dB | 8 / 4 / 3 / 2 | 104.1 / 125.3 / 140.4 / 129.0 |
| `reference` | 130 dB | 10 / 5 / 3 / 3 | 130.0 / 154.4 / 140.4 / 183.0 |

The task's target was at least 90 dB above the folding point with under 0.1 dB of passband deviation to 20 kHz. That target
is ours, and far stricter than the ±1 dB / 40 dB constraints Kahles et al. used to compare filters. `standard` gives 10 dB
over it, for two more coefficients in the first stage.

## Our measurements

These come from the C++ code: impulse responses from `rs_measure ir`, and the up → down chain, as an amp uses it.

| Design, factor, rate | Passband deviation 0–20 kHz | What folds onto 0–20 kHz | Up-path images | Group delay at 1 kHz / 20 kHz (host samples) |
|---|---|---|---|---|
| standard 8x 48 kHz | 3.4e-10 dB | −104.1 dB | −104.1 dB | 5.6 / 13.9 |
| standard 8x 44.1 kHz | 3.4e-10 dB | −104.1 dB | −104.1 dB | 5.6 / 19.9 |
| standard 2x 48 kHz | 3.4e-10 dB | −104.1 dB | −104.1 dB | 3.7 / 11.7 |
| standard 16x 48 kHz | 3.4e-10 dB | −104.1 dB | −104.1 dB | 5.8 / 14.1 |
| fast 8x 48 kHz | 1.3e-07 dB | −78.2 dB | −78.2 dB | 4.3 / 10.6 |
| reference 8x 48 kHz | 9.5e-13 dB | −130.0 dB | −130.0 dB | 6.8 / 16.9 |
| **Butter8 8x 48 kHz** (the old filter) | **−10.4 dB at 20 kHz** | **−27.6 dB** | −27.6 dB | 4.1 / 6.8 |
| **Butter8 8x 44.1 kHz** | **−10.4 dB at 20 kHz** | **−17.0 dB** | −17.0 dB | 3.8 / 6.3 |

**Group delay.** The phase is not linear. The group delay rises toward 20 kHz, because the first stage's transition band
sits just above it. A dry path that must line up with an oversampled one should be delayed by `cascadeGroupDelay()` at the
frequency that matters. Inside the amps everything is oversampled together, so nothing needs compensating. Linear phase was
judged not worth it in the audit.

**An oversampled hard clipper** (a sine at ×4 drive, 48 kHz; aliases landing on 0–20 kHz):

| | 335 Hz | 2.1 kHz |
|---|---|---|
| standard 8x | −95.8 dB | −72.5 dB |
| standard 16x | −107.9 dB | −84.6 dB |
| Butter8 8x | −90.7 dB | −69.9 dB |
| Butter8 16x | −90.4 dB | −71.8 dB |

Butter8 doesn't improve from 8x to 16x: its decimator is the floor. The half-bands gain about 12 dB per doubling, which is
the clipper's own aliasing falling.

A tanh at ×10 drive shows the floor more starkly:

| | 2.1 kHz |
|---|---|
| standard 8x | −112.7 dB |
| Butter8 8x | −64.7 dB |

**Cost per host sample, up and down.** Multiplies are counted exactly; times are thread CPU time on a shared machine,
best of 25 runs.

| Factor | Butter8 | fast | standard | reference |
|---|---|---|---|---|
| 2x | 80 mults, 11 ns | 12, 6 ns | 16, 8 ns | 20, 10 ns |
| 8x | 320 mults, 51 ns | 40, 36 ns | 56, 48 ns | 64, 52 ns |
| 16x | 640 mults, 119 ns | 56, 72 ns | 88, 72 ns | 112, 78 ns |

The half-bands use 6–7x fewer multiplies. They are only 1–1.7x faster in time, because each branch is a serial recursion: the
time is the chain's latency, not its arithmetic. Either way it is about 1% of an amp engine. The UH-20 at 8x is about 4 µs
per host sample; swapping its Butter8 for the half-bands measured 20.3% → 19.7% of a core.

## How an amp adopts it

```cpp
#include <rootstock/dsp/oversampling.h>
rootstock::dsp::Oversampler ovs;                 // or Upsampler / Downsampler separately (an amp's loop returns, sends)
ovs.prepare(OS);                                 // OS = 1, 2, 4, 8 or 16 (others round up); halfband::standard by default
ovs.reset();
// per host sample:
double hi[rootstock::dsp::kMaxOversampling];
ovs.up(x, hi);                                   // replaces up.process(k == 0 ? x * OS : 0.0): no "* OS", no zero-stuffing
for (int k = 0; k < ovs.factor(); ++k) hi[k] = circuit(hi[k]);
const double y = ovs.down(hi);                   // replaces "dn.process every k, keep k == 0"
```

**Non-power-of-two factors.** Rindu picks `ceil(352.8 kHz / fs)`, which gives 12x at 32 kHz. Round it up to the next power
of two with `supportedFactor()`, or design a cascade for that host with
`designHalfbandCascade(hostRate, passbandHz, attDb)`.

**Hosts below 44.1 kHz.** Use `designHalfbandCascade` with a passband under the host's Nyquist. The test suite checks
32 kHz with a 14 kHz passband.

**Swapping the filter changes the sound.** It removes the old filter's top-octave droop (10.4 dB at 20 kHz). That needs the
amp's goldens regenerated, a reference-set check and the usual A/B. It is not a bit-identical change.

## Where it is used

- Phase 1: the new standard for all three amps, replacing `Butter8`.
- The UH-20 power-section prototype (see `aliasing-in-feedback-solves.md`) uses it twice:
  - for the main 8x;
  - for a 2x/4x region around the power section alone.

## Sources

- P. P. Vaidyanathan, *Multirate Systems and Filter Banks*, Prentice Hall, 1993 (polyphase decomposition, ch. 4–5).
- M. Lutovac, D. Tošić, B. Evans, *Filter Design for Signal Processing Using MATLAB and Mathematica*, Prentice Hall, 2001
  (elliptic half-band design).
- R. A. Valenzuela, A. G. Constantinides, "Digital signal processing schemes for efficient interpolation and decimation",
  *IEE Proceedings G* 130(6), 1983.
- J. Kahles, F. Esqueda, V. Välimäki, "Oversampling for Nonlinear Waveshaping: Choosing the Right Filters", *J. Audio Eng.
  Soc.* 67(6), 440–449, 2019. doi:10.17743/jaes.2019.0012.
- L. de Soras, HIIR (polyphase IIR half-band library), for the structure; not used as a source of code.
