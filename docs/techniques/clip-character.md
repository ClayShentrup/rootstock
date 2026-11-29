# Clip as a character knob (our method)

**Status:** our design, the specification for Clip on all three amps (2026-11-28). It superseded two earlier designs the same
day:
- a 2–23× drive stage (too strong at gain 4);
- a gain-tracking drive (the same LED overdrive at every gain).

## The idea

**Gain sets how much distortion there is. Clip sets what kind.**

Clip holds the *perceived* amount of distortion fixed while it changes how that distortion is made:
- **At 0** it is all the JFET stages' soft squash.
- **Turning Clip up** shifts the same apparent amount onto asymmetric LED clipping, two LEDs one way and one the other, while
  the gain around the stages comes down to compensate.

## The hardware

A dual-gang Clip pot: one gang raises the LED drive, the other lowers the stage gain. Where a measured law is needed, digital
pots set both from a table; Hanwell's 1.3 and the UH-20's round 4 use PGA2311-style gain-neutral gangs. The LED drive sits at
a node that actually reaches the LEDs' knee at every gain setting. Below the knee the stage is unity at every Clip setting,
within 0.01 dB on Hanwell: it adds clipping, never gain.

## Why perceived distortion, not THD

At equal THD a hard clipper sounds more distorted than a soft one: it has more high harmonics. So Clip is matched by a
perceptual measure:
- **Rnonlin.** Tan, Moore, Zacharov and Mattila 2004, after de Santis 2007: a 40-band gammatone model of how distorted a
  signal sounds against its clean version.
- **pdl.** Its perceived distortion level, pdl = 10 log10(1 / R² − 1).

## The criterion (`clip_character` in the sanity suite)

At each gain context, sweeping Clip 0 → 10 must:
- hold loudness within ±1 LU;
- hold pdl within one unit of the gain knob at that context (floor 1 dB);
- unless Clip 0 is clean (pdl under −10.5 dB), be audible in both halves of its travel: Rnonlin of Clip c against Clip 0
  under 0.985;
- unless clean, move at least one cab-on texture descriptor past its just-noticeable difference:
  - harmonic spread 1 dB;
  - crest 0.5 dB;
  - roughness 17%;
  - attack 1 dB;
  - sharpness 10%.

At clean settings there is little distortion to convert, so Clip is subtle there. That is accepted as the specification.

## A finding

Sharpness and waveform flat-tops can't carry this through a cab:
- **Sharpness.** In a synthetic soft-to-LED morph at constant pdl, through a 100 Hz–4.86 kHz fourth-order cab, DIN sharpness
  moves only 2.5–5% over the whole shift. Its just-noticeable difference is about 10%.
- **Flat-tops.** They don't survive the cab's filtering.

So texture is judged by the audible difference itself, plus the descriptors that do survive a cab.

## Sources

- C.-T. Tan, B. C. J. Moore, N. Zacharov, V.-V. Mattila, "Predicting the perceived quality of nonlinearly distorted music and
  speech signals", *J. Audio Eng. Soc.* 52(7/8), 699–711, 2004.
- A. de Santis, *Perceptual distortion measures*, thesis, 2007 (the Rnonlin implementation details followed).
