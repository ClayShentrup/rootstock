# Realistic supply sag (our method)

**Status:** our method, adopted on Hanwell 1.3 and the UH-20 round 5 (2026-11-28). It replaced a "bloom" design that failed
in listening: the level dipped and swelled back while playing.

## The model

**Sag is the supply's source impedance into a reservoir, and nothing else.**
- **The physics.** The transformer and rectifier have a resistance R. The reservoir capacitor C hangs on the rail. The amp's
  current pulls the rail down through R and C, so the time constant is R·C, about 10 ms in Fractal Audio's documentation of
  the effect (Axe-Fx range 0–100 ms).
- **The model.** The rail is solved per sample from the circuit's actual current draw: the speaker current through the class
  AB stage, plus the quiescent current.
- **No extra stages.** There is no separate envelope follower, and no high-pass "bloom" term.

## Why: what failed

Hanwell's `ranges` Sag, an envelope minus a slow 0.47 s high-pass, made Sag 10 "much quieter, then it comes back after a
second". That is a pumping compressor, not a supply.

A real supply:
- droops within milliseconds of the attack;
- stays down while the load stays up;
- recovers only as the playing decays, over about 100–300 ms.

You hear it as sponge, earlier breakup and longer sustain, with only a dB or two of loudness change.

## Why sag can't squash the attack in a JFET + LM3886 amp

We measured this on Hanwell. Even with a power stage that draws more current when overdriven, real supply sag doesn't lower
the attack's level relative to the note's body:
- the preamp and the clipped power amp already flatten the pick;
- many DI notes swell in.

Fractal's model agrees on the mechanism: a fast supply *emphasises* the pick attack (it lands on the full rail) and
compresses what follows. Squashing the attack itself is "squish", a different mechanism (cathode-bias excursion), not sag.
Only an attack-keyed detector, which is a compressor, would squash it, and that isn't allowed.

## The targets

| Target | Measured |
|---|---|
| Breakup when digging in | soft-pick THD 2.8 → 10% at gain 4 on Hanwell |
| Brown-out | 2–3 dB |
| Tail | slower |
| Sag 0 | bit-identical to the stiff supply |

The UH-20's round 5 puts its source impedance on the long-tailed pair's ±15 V rails:
- speaker current × up to 16 Ω;
- a 16 V droop limit;
- an ideal-diode reservoir, 3.1 ms / 68 ms.

At hot settings that gives −6.0 to −6.3 dB of level and no pumping: at most 0.37 dB.

## The criterion (sanity suite)

- **No pumping:** momentary loudness must not rise more than 1 dB on a flat or decaying held input. A held chord may only fall.
- **Sag's quarters** are measured by what it does: THD when digging in, sponge and brown-out (Rindu counts its brown-out as a
  quarter's effect). A loudness change alone doesn't count.

## Still to model, each as real circuit and SPICE-checked

1. Ripple that grows under load (the rectifier and reservoir).
2. Squish, as bias excursion in a source-biased power-character JFET pair.
3. A slower second supply for that pair, where it's missing.

## Sources

- Fractal Audio Systems, Axe-Fx III owner's manual and wiki, Amp block power-supply parameters (Supply Sag, B+ Time
  Constant).
- R. Aiken, "What is 'sag'?", aikenamps.com (rectifier and reservoir source impedance in guitar amps).
