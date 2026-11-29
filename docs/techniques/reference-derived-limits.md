# Reference-derived per-amp limits (our method)

**Status:** our method (2026-11-28), applied to Hanwell's tone floors and the UH-20's Bass and quarter floors.

## The rule

When a generic QA threshold conflicts with the real reference circuit:
- derive that amp's limit from the reference circuit's own measured behaviour, less a small margin;
- get the feel right with pot laws (tapers), not by reshaping the circuit;
- document the derivation in the spec, next to the number.

## Why

The amps are translations of real circuits. Authenticity to the reference, and to the capture matches, matters more than a
number a reviewer guessed. But audibility still comes first: every knob must still be clearly audible and evenly spread (see
`knob-laws-and-glide.md`). A per-amp limit lowers a range floor only where the reference itself measures lower. It never
excuses a dead quarter.

## Cases

**Hanwell's Middle.**
- **The conflict.** The round-2 suite wanted at least 10 dB of range at 500 Hz. A stock 2203-type tone stack can't reach it:
  ngspice measures 4.6 dB.
- **The decision.** Keep the stock stack, and set the floor at 4.3 dB. Bass's top-quarter share is 12% (it measures 13–14%).
- **Small-signal floors,** at the stock stack's values less 0.3 dB:

  | Knob | Floor |
  |---|---|
  | Bass | 11.5 dB, top quarter 0.8 |
  | Treble | 6.3 |
  | Middle | 1.6 (500 Hz re 2 kHz) |
  | Presence | 1.9 dB each way at Feedback 10 |

- **Feel.** It comes from pot laws that make every quarter ≥ 1 dB and every share ≥ 15%.

**The UH-20's Bass.**
- The stock Mark-style tone stack, in ngspice, spans 6.4 dB at 100 Hz, so the floor is 6.0 dB. The review's 12 dB was a
  generic guess.
- A 7.5k audio pot puts 21 / 29 / 30 / 17% of the range in each quarter, so every quarter gets at least 1 dB.
- Its tone knobs at lead settings take `quarter_floors`, because a tone stack ahead of saturating stages fades there, in the
  reference as well.

## How to apply

1. Build the reference stage in SPICE with its stock values and laws. Measure the quantity the check measures, in the same
   context.
2. Set the per-amp limit to that value less a small margin (about 0.3 dB). Record the measurement and the netlist in the
   spec's notes, using the suite's `tone_min_db`, `tone_dead_share`, `small_signal` knob contexts and `quarter_floors`.
3. Keep the knob audible with its taper. Change the circuit's values only if no taper can pass.
4. Never use this to lower a limit the reference *can* meet.
