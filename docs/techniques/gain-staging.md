# Gain staging against the reference amp (our method)

**Status:** our method, derived on Hanwell 1.3 and Rindu 2.1–2.2.

## The rule

**A power section must not limit before its reference amp's would.**

Each amp is a JFET + class AB translation of a valve-era reference. The translation has to put every stage's *knee* (where
it starts to squash) at the same place relative to the playing as the reference's. A stage's knee relative to its input
level is what decides which stage distorts first, and so what the amp sounds like.

The levels in volts don't carry over, because a J201 and an ECC83 have different scales. The knees do.

## Why

A power section that is too sensitive makes the amp's character the power section's at almost every setting. It also
flattens picking dynamics: a power stage driven past its knee by soft playing has nowhere left to go when you dig in.

## Measured cases

**Hanwell 1.2 → 1.3.**
- **The fault.** Its power section matched the valve pair's grid scale directly. That put the power stage's knee at 0.17 V
  into the phase inverter, where a 2203-type amp's is about 1.4 V: 18 dB too sensitive. From Master 2–3, at any real Gain,
  the power section was the limit.
- **The fix.** 10 dB less drive into the power-character gates (`PW_SENS = 0.316`). The loop gain was kept, so Feedback and
  Presence behave as before, and the output was made up (×2.64).

**Rindu 2.0 → 2.1 → 2.2.**
- **2.0.** The TL072 between the pairs had a gain of ×2.14, so the phase inverter's full swing drove the power pair ten times
  past its knee. Even soft picking was torn: distortion within 2 dB of the fundamental at −30 dBFS, and only 1–2 dB of
  clean-up.
- **2.1.** The stage attenuates instead (×0.6), and the master divider went from 0.395 to 0.28. Soft picking at the hottest
  preset is now 12.5 dB under the fundamental, and cleans up by 11 dB.
- **2.2.** The stack → pair divider (`kMix`) went from 0.28 to 0.18 (−3.8 dB), and the LM3886's gain rose by the same 3.8 dB.
  At 0.28 the power section still shaved the loudest picks at the defaults. At Volume 7 / Master 9 a soft pick sat 3 dB
  under its knee, so a 15.6 dB difference in picking came out as only 4 dB. The speaker, the Sag current and the Glass loop
  see what they did at clean settings.

## The criteria (in the sanity suite)

- **Dynamics:** a 15.6 dB pick difference (196 Hz at 0.03 and 0.18) must come out at least 6 dB apart at every preset and
  dynamics context.
- **Breakup knee:** from −30 to −10 dBFS in 1 dB steps, distortion may rise at most 6 dB per dB of input. Distortion comes on
  gradually with picking strength, not at a cliff.
- **Touch:** the amp cleans up with softer picking, and soft-picking distortion stays under the spec's ceiling.
- **Probe the nodes.** Measure each stage's node voltage against its knee (for example "Q3 within 80% of its limit"), not
  just the output's THD. A clipper placed where the signal never reaches its knee is inert: Hanwell's first Clip, on a node
  that a grid clamped first, was.

## How to apply

1. Find the reference amp's knee input level for each stage, from SPICE or published curves. For a 2203-type power section,
   the phase inverter's input at the onset of power-stage clipping.
2. Set the translation's dividers so each JFET stage reaches its knee at the same input. Keep loop gains, and fix the level
   with the output stage or the output calibration.
3. Run dynamics, knee and touch at every gain context. A failure means a knee is in the wrong place. Don't relax the check.
