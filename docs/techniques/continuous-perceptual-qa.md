# Continuous, perceptual QA criteria (our method)

**Status:** our method (2026-11-28).

## The rule

**No point exceptions.** An amp's behaviour is continuous in its knobs. A failing check at one setting, excused as a "known
exception", stops being excused as soon as any knob moves an infinitesimal amount, yet the problem is still there. An
exception at one sampled point hides a whole neighbourhood of the same fault. It is a testing artefact, not a decision.

So:
- **Fix the cause.** For example, polyBLAMP for a hard clamp, ADAA for a memoryless curve, or an oversampling region for a
  switching feedback loop (`aliasing-in-feedback-solves.md`).
- **Or define the criterion continuously and perceptually,** over a region of settings, not at corners. For aliasing:
  inaudible under the masking of the note's own harmonics, at every point of a grid that covers the hot region.
- **If a real trade-off remains,** CPU against aliasing for instance, present it as a region with numbers ("4x passes
  everywhere at 51% of a core; 2x passes the suite's limits but leaves these points audible"), never as one setting.

## Why

Every slip that reached the listener was a check written leniently, or measured only at a few corners:
- blocking at the top of a Drive knob;
- an inert or pumping Sag;
- a top octave 1 dB hot;
- a 128 kHz oscillation;
- dead or bunched tone knobs.

The audit found the suite measured aliasing only with the cab on, only at 48 kHz, with a ±250 Hz mask, against an 8x
reference. That hid the Butter8 floor in all three amps.

## The gate before anything is released

1. **The strict suite at 0 FAIL,** with no `known_exceptions` for audio problems.
2. **An independent review:** a fresh reviewer, given the code and knobs but not the builder's conclusions, tries to break the
   amp. Every finding is fixed or explicitly decided.
3. **A per-knob table, read by a person:** the effect per quarter for every knob at clean, crunch and lead contexts.
4. **Real player use:** the web player and presets measured as a player would use them, including CPU and underruns.

## A region criterion for aliasing (proposed)

This is a proposal; the QA suite's owner decides its final form.
- **Grid.** For every amp, a grid over the hot region: each gain knob across its top half, tone knobs at their extremes,
  input 0.2 / 0.3 / 0.5, test notes 880 and 1318 Hz, cab on and cab off, at 44.1 and 48 kHz.
- **Reference.** A 32x reference build, not 8x.
- **Measure.** At every point, an alias-to-mask ratio: per critical band, the off-harmonic energy against the masking
  threshold the harmonics cast (a spreading function in Bark, a tonal masker offset and the threshold in quiet), at a stated
  listening level.
- **Pass.** Under 0 dB everywhere. The report gives the worst point and the share of the region above 0 dB, so a trade-off
  is seen as a region.

The UH-20 study used a simplified version of this (Schroeder spreading, Johnston's tonal offset, at 90 dB SPL), alongside
the suite's off-harmonic share.

## Sources

- J. D. Johnston, "Transform coding of audio signals using perceptual noise criteria", *IEEE J. Sel. Areas Commun.* 6(2),
  314–323, 1988.
- M. R. Schroeder, B. S. Atal, J. L. Hall, "Optimizing digital speech coders by exploiting masking properties of the human
  ear", *J. Acoust. Soc. Am.* 66(6), 1647–1652, 1979.
- ITU-R BS.1387 (PEAQ), for the outer-ear weighting and the noise-to-mask ratio.
