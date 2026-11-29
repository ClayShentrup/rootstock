# Rootstock roadmap

Phase 1 (v0.1.0) added new shared primitives that none of the amps had yet. Phase 2 moves the code the amps already share,
by copy, into Rootstock. Each amp then keeps only its own circuit.

## When

Phase 2 starts after the current releases ship:
- Hanwell 1.3.0
- Unterholz UH-20 0.5.0
- Rindu 2.2.0

Moving shared code while three builders are changing it would mean merging three moving copies.

## The rule for every move

A move changes where the code lives, never what it computes.

1. **Pick one copy as the base** and port the other amps' extra features into it behind their own names. Don't average the copies.
2. **Run the null test on every amp.** Render the amp's reference set (`tests/reference`) and golden tests (`tests/golden`) before and after the switch. The output must be bit-identical: a null at -inf dB, compared with `cmp`. A move that can't be bit-identical isn't a move: it becomes a sound change with its own A/B, done separately.
3. **Keep the amp's CI green** at each step: pluginval, the sanity suite at 0 FAIL, `web_parity` both ways, `check_samples`, and the reference set.
4. **Move one area per pull request, per amp,** in the order below. The order goes from the fewest dependencies to the most.

## What moves where

Line numbers are from the branches as of 2026-11-28 (Hanwell `ranges`, UH-20 `ranges`, Rindu `v2.2`) and will drift.

### 1. Filters and resampling: `rootstock/dsp/filters.h`

| Now | Notes |
|---|---|
| Hanwell `source/dsp/TubeKit.h:19-50` (`Biquad`, `Butter8`) | Has `lp1`/`hp1`. |
| UH-20 `source/dsp/UH20Engine.h:40-80` | Reformatted; adds `bp2`; no `lp1`/`hp1`. |
| Rindu `source/dsp/Rindu.h:104-162` | Adds Vicanek matched sections (`matched`, `mlp2`, `mhp2`, `mpeak`). |

- The coefficient code is the same in all three, and `Butter8` is identical.
- Merge into one `Biquad` with every method: `lp1`, `hp1`, `bp2` and the matched forms.
- `Butter8` is retired as each amp adopts `rootstock::dsp::Oversampler`. That adoption is a sound change, so it isn't part of this null-tested move.

### 2. Knob laws, glide, clamps: `rootstock/dsp/knobs.h` (already there)

`clampd` is copied three times (`tk::`, `uh20::`, `rnd::`). `taperA` is a different function under the same name in each amp:

| Amp | `taperA` |
|---|---|
| Hanwell `TubeKit.h:17` | Piecewise quadratic. |
| UH-20 `UH20Engine.h:81` | Two-segment linear, kept for the record; its live law is `audioLaw` = (81^x - 1) / 80. |
| Rindu `Rindu.h:92` | `expLaw(x, 81)`, the same as the UH-20's `audioLaw`. |

- `AudioTaper(0.5, 0.1)` is exactly (81^x - 1) / 80, so the UH-20's and Rindu's laws move bit-identically. Check: `std::expm1(L x) / std::expm1(L)` against `(pow(81, x) - 1) / 80` must be compared bit for bit. If they differ in the last place, keep a `legacyExp81()` that matches.
- Hanwell's quadratic law moves as a named `CustomTaper` or a legacy function.
- The per-amp laws stay in the amps (`levelLaw`, `bassLaw`, `trebleLaw`, `middleLaw`; `lawVolume`, `taperMaster`, `sagLaw`), now expressed through Rootstock's laws.

Glide, with each amp's constants kept as parameters:

| Amp | Glide |
|---|---|
| Hanwell | Linear over 30 ms, rebuild every 16 samples. |
| UH-20 | One-pole, tau 10 ms (Bright 40 ms), rebuild every 32 samples. |
| Rindu | Rebuild every 1 ms; mixes and output over 5 ms. |

`Glide` must reproduce each exactly. Hanwell's ramp is computed from `glidePos / glideLen` at each rebuild, which `Glide::Linear` matches only if its rebuild points line up. Test that before moving.

### 3. Guards: `rootstock/dsp/guards.h` (already there)

Only the UH-20 has guards today:
- the input at `UH20Engine.h:163`;
- a reset on divergence at `:178`;
- an `isfinite` check in `JfetKit.h:591`.

Replace them with `sanitize` and `DivergenceGuard`. Hanwell and Rindu gain them as a new feature: they are bit-identical whenever nothing is non-finite.

### 4. The JFET and op-amp kits and the Network builder: `rootstock/circuit/`

There are two lineages:
- **Hanwell `JFETKit.h`** (531 lines): table-based, with cubic cells and prefix integrals (ADAA means). Its `Network` lives in `TubeKit.h:89-189`.
- **UH-20 `JfetKit.h`** (646 lines) and **Rindu `JfetKit.h`** (640 lines): a fork with per-sample solves. `diff` gives 470 changed lines between them.

All three use `namespace jk`, and the J201 constants are identical. Naming differs (`BETA` vs `Beta`).

Proposed files:

| Rootstock file | From | Divergences to reconcile |
|---|---|---|
| `circuit/network.h` (`Network<N>`) | Hanwell `TubeKit.h:89-189`; UH-20 `JfetKit.h:19-146`; Rindu `JfetKit.h:11-131` | All three share the trapezoidal state-space core (KMAX 6) and keep their state across rebuilds. Hanwell adds two current ports (`ports`, `portOpen`, `commit`, `Z/Pd/Pv`). UH-20 and Rindu add the injection node, `initDC`, `portG/portJ/portJi/injV/outV`, `rOut` and `process(vs, i)`. The UH-20 also keeps the state of a part whose value changed (the switched capacitor, l.55-61). Rindu's `used` is a member, so a rebuild doesn't allocate; take that everywhere. One class with all of these. |
| `circuit/j201.h` (J201 model) | all three | Hanwell's `ig` is diffusion only. UH-20 and Rindu add recombination (`Isr=1.091p, Nr=2`) and have `idd` and `igd`, written in different algebraic forms (UH-20 l.165, Rindu l.150). Rindu adds `facExact`, the `FacTable` Hermite table and `openBelow()`. Keep both `ig` variants by name; Hanwell keeps diffusion-only to stay bit-identical. The channel no longer needs reconciling: the smooth-cutoff model (`rootstock/dsp/jfet.h`, `ParkerSkellern` + `j201::kSmooth`) replaces each amp's level-1 `id`/`idd` first, as a sound change of its own (see `docs/techniques/smooth-jfet-cutoff.md`), so this move carries only the gate-junction variants. |
| `circuit/solvers.h` | UH-20 / Rindu | Shared: `newton<n>` (finite-difference Jacobian), `solve1`, `lambertW` (5 iterations; Hanwell's `lambertWln` uses 6), `diodeString`, `gateClamp`. Rindu: `lambertWc` (early exit), `gaussStep`, `newtonJ` (analytic Jacobian), the `DiodeString` functor, `gateClampFast`. UH-20: `DiodeStringSolver`, `gateOff()`, the 4-argument `gateClamp` and the stateful `GateClamp`. Every variant moves under its own name. The iteration counts are part of the sound, so a 5-iteration and a 6-iteration Lambert W stay separate functions. |
| `circuit/stages.h` | all three | UH-20 / Rindu share `CSStage`, `SourceFollower`, `GainFollower`, `JStage`, `LongTailPair`. The UH-20 adds `JStage::tickLin`, `LongTailPair::side/tickFast/tickZdf`. Rindu adds `CSStage::constants/tickFast/advance` and `GainFollower::tickFast`. Hanwell's table-based `CSStage`, `CSBypassed`, `Follower`, `DiffPair` and `CoupledGate` move as `tab::` variants. Rindu's own `CoupledGate` (`Rindu.h:458`) is not Hanwell's: keep both. |
| `circuit/tables.h` | Hanwell `JFETKit.h` (`Tab1/2/3`, `cubicCell...`, `parallelRows`); Rindu `Rindu.h` (`StageTable`, `BypassTable`, `StringTable`, `Adaa`, `cellInt`) | Two ADAA table implementations: Hanwell's cubic prefix integrals and Rindu's `cellInt`. Both stay, with `rootstock::dsp::TabulatedCurve` as the linear-interpolation option. Hanwell's `JK_THREADS` table build (std::thread, off in WASM) moves as an option. |
| `circuit/tube.h` | Hanwell `TubeKit.h` (`Koren12AX7`, `EL84`, `TriodeStage`, `CathodeFollower`, `gridRoot`, `CoupledGrid`, `gridClamp`, `LTP`) | Only Hanwell's 1.0.x valve history and the valve reference circuits use it. It moves last, or stays in Hanwell. |

Each amp's profiler counters (`JK_COUNT`, `UH20_PROFILE`, `hwprof`, `rnd::prof`) become one `rootstock/dsp/profile.h`, compiled out by default.

### 5. Supply and speaker networks: `rootstock/circuit/supply.h`, `speaker.h`, `cab.h`

None of these are shared code today. Each amp has its own, and only some are near-copies:

| Part | Hanwell | UH-20 | Rindu |
|---|---|---|---|
| Supply / sag | `Hanwell.h:532 supply()`, constants generated into `HanwellCircuit.h` | `UH20Engine.h:340-379`: unregulated bridge, `SagParts`, a transconductor sag, `softRail` | `Rindu.h:1033-1060`: `sagStep()` (a V-to-I sink on an LM317 rail), `sagLaw`, `rail()` |
| Speaker | Thiele-Small `Network<4>` (`SPK_RE/LE/FS/QMS/QES`) | an electrical-equivalent `Network<3>` (`Re/Le/Res/Lces/Cmes`) | Thiele-Small `Network<3>`, inline values |
| Cab | 7 biquads from `kCab[18]` | an analog active cab simulator (Sallen-Key + MFB) | the same 7-biquad `kCab[18]` structure as Hanwell, different coefficients |

What to share:
- A reservoir builder: source impedance into the reservoir, with a rectifier.
- A Thiele-Small speaker builder: Hanwell and Rindu directly; the UH-20's parameter set converts.
- The `kCab` 7-biquad cab: Hanwell and Rindu.
- `softRail`.

The circuits that are each amp's own (the sag mechanisms) stay in the amps.

### 6. Netlist generator and SPICE harness: `rootstock/hardware/`

- **Hanwell** is the only repo with a generator: `hardware/design.py` writes `HanwellCircuit.h`, and `netlist.py` writes the whole-amp ngspice netlist. `verify/` holds `ac.py`, `tran.py`, `loop.py`, `ranges.py`, `make_spice_golden.py`, `nodes.cpp` and `plugin_probe.cpp`.
- **UH-20:** hand-written `.cir` files, `rhythm.py` (a netlist writer and runner) and `verify/compare.py`. About 50 committed `rhythm_*.cir/.txt` artefacts belong in CI output, not in git.
- **Rindu:** template netlists (`rindu.cir.tmpl`, `drive.cir.tmpl`), `verify_rindu.py` and `verify_drive.py`. Five near-identical `match_*.py` fitting scripts collapse into one.
- **Shared verbatim:** `spice/j201.lib` and `koren.lib` are identical in all three. `spice/tube_stage.py` is identical in the UH-20 and Rindu; Hanwell's differs by one label.

The move:
- `j201.lib` and `koren.lib` into `rootstock/hardware/spice/`. (`j201.lib` is there already, beside `j201_ps.lib`, the smooth
  J201 and its numpy twin `j201_ps.py`.)
- One Python package `rootstock.spice`: netlist writer, ngspice runner, the AC/transient comparison against a C++ node probe, and the fitting helpers.
- Hanwell's `design.py` → header generator as the pattern for the others.

The null test here is on the generated files: they must be byte-identical before and after.

### 7. Web player: `rootstock/web/player/`

`docs/play/player/`:
- `knob.js`, `player.css`, `render.js`, `render-worker.js` and `wasm-amp.js` are identical in all three.
- `player.js` and `worklet.js` are identical in Hanwell and the UH-20. Rindu adds an overload guard: `worklet.js` +34 lines (a trial render, held/fade, an `overload` message, a test hook) and `player.js` +10 lines (a buffered fallback and a slow-device warning).

The move:
- Take Rindu's versions as the base, since the guard is a feature the others want.
- Each amp's `docs/play/` keeps only `amp.js`, `index.html`, `build.json`, its `.wasm` and its CSS.
- `build_web.sh` (45 lines, the same script with names swapped) becomes one script that takes the source list from the amp.

The null test is `web_parity.mjs` and `worklet_test.mjs` on every amp. The player is not part of the audio, so "identical" here means identical test output.

### 8. QA suite: `rootstock/qa/`

The suite is owned by its own agent and lives in `studio-tools/amp-sanity/`. The amps vendor copies:
- `perceptual.py` and `check_samples.py` are identical to the master in all three.
- `amp_sanity.py`: the UH-20's copy is identical to the master. Hanwell's and Rindu's lack the newer `quarter_floor()` / `quarter_floors` support.
- `reference_check.py`: the master is a Hanwell-shaped template. Each amp differs only in the constants block at the top (`DEFAULTS`, `SETTINGS`, knob names, the reference build flag). The UH-20's `BANDS` stop at 8 kHz; the master's go to 20 kHz. That's a real divergence: the 20 kHz rule from the top-octave A/B applies to every amp.

The move:
- The suite's master copy moves into Rootstock (with its agent's agreement), so the amps take it as a submodule instead of vendoring.
- The per-amp parts are data: `tests/sanity/<amp>.json` and a small `reference_settings.py` per amp.

The null test is the suite's report itself, the same PASS/WARN/FAIL rows and numbers on every amp.

### 9. Sample tools: `rootstock/tools/`

- `check_samples.py` is identical in all three.
- `render_samples.py`: Hanwell 34 lines, UH-20 88, Rindu 83. They share the docstring contract (`permutations.txt`, `group=`, -18 LUFS, Opus, `levels.json`). The UH-20 and Rindu add `--check-labels`.
- `web_parity.mjs`: Hanwell 94 lines, UH-20 105, Rindu 140. They differ in channel handling, the tail and the limits.
- The CLI harnesses share their WAV reader and writer verbatim: `hanwell_cli.cpp` l.15-55 and `rindu_cli.cpp` l.17-56. `uh20_cli.cpp` is raw f32.

The move:
- One `render_samples.py` with the union of features.
- One `cli_common.h`: WAV I/O, `key@seconds=value` automation, `--presets`, `--probe`.
- The UH-20's CLI moves to WAV, or keeps f32 behind a flag.

The null test is the rendered sample files, byte-identical before re-encoding, and the same Opus output with the same encoder.

### 10. CI and installer templates: `rootstock/ci/`

- All three `build.yml` files have the same skeleton: macOS universal + Windows; ctest; pluginval at strictness 10 on every rate and block size; the sanity suite; the reference set; `check_samples`; `build_web.sh --check`; `web_parity`; `worklet_test`; Emscripten; `pkgbuild`; ISCC; release.
- They differ in:
  - the UH-20's `perceptual.py --selftest` and zip bundles;
  - `--check-labels` in the UH-20 and Rindu;
  - the nofma parity limit: -140 for the UH-20, -135 for the others;
  - Rindu dropping `--ref-cli`.
- The installers (`installer/<amp>.iss`, 27 lines each) are one Inno Setup template with names swapped. None sets an `AppId`, so each gets a fixed one when they move. Without one, an upgrade can't find the installed copy.

The move:
- Reusable workflows (`workflow_call`) and a composite action in Rootstock, taking the amp's name, targets and limits as inputs.
- One `.iss` template.

The null test is the built artefacts. Each amp's release job produces the same package contents (`pkgutil --expand` / file lists compared).

## Not moving

Each amp's circuit stays in its own repo:
- the engine (`Hanwell.h`, `UH20Engine.h`, `Rindu.h`), its parts list and its knob laws;
- its presets, samples and pages;
- Rindu's effects (chorus, echo, reverb, pedal), until a second amp needs one.

Rindu's and Hanwell's `DelayLine` are identical except for Rindu's `tapInt`, so a shared delay line is the first candidate when that happens.
