# Rootstock

Rootstock is the shared root of a family of open-source guitar amps. Each amp is its own variety, grafted onto one proven root.

The amps are JFET + class AB circuits: J201 stages, op-amps and an LM3886 power amp. Each is designed as a buildable netlist,
verified against ngspice, and simulated part by part. They ship as VST3, AU and CLAP plug-ins, a standalone app and a WASM
web player, all from the same engine. Rootstock holds what they share:
- the numerical methods;
- a notebook explaining each technique;
- in [phase 2](ROADMAP.md), the circuit kits, tooling and CI they now copy between them.

## What's in it (v0.1)

`rootstock::dsp` is a header-only C++17 library. It has no dependencies, builds for WASM (Emscripten), and is real-time
safe: no allocation and no locks in any process call, which the unit tests check.

| Header | Provides |
|---|---|
| `rootstock/dsp/oversampling.h` | polyphase IIR half-band up/downsampling, 2x/4x/8x/16x (`Upsampler`, `Downsampler`, `Oversampler`); designs from `tools/design_halfband.py` (`halfband::fast`, `standard`, `reference`) plus a run-time designer |
| `rootstock/dsp/adaa.h` | first-order ADAA (`Adaa1<Curve>`) for tanh, rational, algebraic, cubic and hard-clip curves; tabulated curves with exact antiderivatives (`TabulatedCurve`, `TabulatedAdaa1`) |
| `rootstock/dsp/polyblamp.h` | 2- and 4-point polyBLAMP/polyBLEP: `BlampClipper<P>`, and `CornerCorrector<P>` for correcting a signal downstream of a switch |
| `rootstock/dsp/zdf.h` | zero-delay feedback: `solveLinearLoop`, `solveLoopLinearImplicit`, `solveLoopNewton`, `KMethodTable`, `solveAdaaLoop` |
| `rootstock/dsp/knobs.h` | `AudioTaper` (smooth, fixed point, no kink), `reverseLog`, `CustomTaper<N>` (monotone C¹), `Glide` (one-pole or linear, rebuild cadence) |
| `rootstock/dsp/guards.h` | `sanitize`, `sanitizeBlock`, `isFinite`, `flushDenormal`, `DivergenceGuard` |
| `rootstock/dsp/jfet.h` | the J201 with a smooth cutoff: `ParkerSkellern` (ngspice's JFET level 2; drain current with exact gm and gds, the saturation current's antiderivative for ADAA), `FastParkerSkellern<Card>` (the same device from two tables: within 3e-7, C1, no exp/log/sqrt/divide; 1.8x level 1 saturated in a Newton chain), `ShichmanHodges` (level 1, for A/B), cards `j201::kSmooth`/`j201::Smooth`, `j201::kMeasured`/`j201::Measured` (the knee fitted to the J201's datasheet output curves) and `j201::kLevel1`; ngspice cards in `hardware/spice/j201_ps.lib` |
| `rootstock/dsp.h` | all of the above |

## Using it in an amp

Add it as a submodule:

```sh
git submodule add https://github.com/ClayShentrup/rootstock extern/rootstock
```

Then add it in CMake:

```cmake
add_subdirectory(extern/rootstock)
target_link_libraries(YourAmp PRIVATE rootstock::dsp)
```

Rootstock's own tests and tools build only when it is the top-level project, so an amp's build is unaffected.

Then, for example:

```cpp
#include <rootstock/dsp/oversampling.h>
rootstock::dsp::Oversampler ovs;
ovs.prepare(8);                                    // halfband::standard
double hi[rootstock::dsp::kMaxOversampling];
ovs.up(x, hi);                                     // no "* OS", no zero-stuffing
for (int k = 0; k < ovs.factor(); ++k) hi[k] = circuit(hi[k]);
double y = ovs.down(hi);
```

The notebook pages say where each technique is used, and the oversampling and guards pages show how an amp adopts them.

## The technique notebook

[docs/techniques](docs/techniques/README.md) has one page per technique: what it is, why we use it, the math, the sources,
our measurements and where it's used.
- **Published methods:** [half-band oversampling](docs/techniques/oversampling-halfband.md), [ADAA](docs/techniques/adaa.md),
  [polyBLAMP](docs/techniques/polyblamp.md), [zero-delay feedback](docs/techniques/zero-delay-feedback.md),
  [knob laws and glide](docs/techniques/knob-laws-and-glide.md), [guards](docs/techniques/guards.md),
  [a smooth JFET cutoff](docs/techniques/smooth-jfet-cutoff.md).
- **Methods derived in this project:** [antialiasing inside a feedback solve](docs/techniques/aliasing-in-feedback-solves.md),
  [gain staging](docs/techniques/gain-staging.md), [Clip as a character knob](docs/techniques/clip-character.md),
  [realistic sag](docs/techniques/realistic-sag.md), [reference-derived limits](docs/techniques/reference-derived-limits.md),
  [continuous perceptual QA](docs/techniques/continuous-perceptual-qa.md),
  [circuit-first design](docs/techniques/circuit-first-design.md).

## Building, testing, measuring

```sh
cmake -S . -B build && cmake --build build && ctest --test-dir build      # unit tests (also: emcmake cmake ... for WASM)
python3 tools/design_halfband.py --check include/rootstock/dsp/halfband_designs.h
python3 tools/jfet_spice.py --check tests/data/jfet_ngspice.h                 # needs ngspice: re-runs its level-2 J201
python3 tools/measure_all.py                                              # needs numpy + scipy; writes docs/measurements/
```

The measurement scripts drive the compiled C++ (`rs_measure`, `rs_bench`), so every published number comes from the shipped
code. CI runs on macOS and Ubuntu (Release, plus an ASan/UBSan build), runs the tests under Emscripten and node, checks the
coefficients and runs every measurement script.

## The amps

- [Hanwell](https://github.com/ClayShentrup/hanwell)
- [Unterholz UH-20](https://github.com/ClayShentrup/unterholz-uh20)
- [Rindu](https://github.com/ClayShentrup/rindu)

The amps' test DIs come from Broken Ladder recordings, as published on the amp pages.

## License

AGPL-3.0-or-later, the same as the amps. See [LICENSE](LICENSE).
