# Circuit-first design (our method)

**Status:** the method behind all of these amps.

## The rule

**The deliverable is a buildable circuit. The plug-in is a simulation of that exact netlist.**

1. **Design the schematic first,** from ordinary parts:
   - J201 (or 2N5457/LSK-class) JFET stages;
   - op-amps;
   - LEDs and diodes;
   - R, C and pots;
   - a class AB power stage (discrete or an LM3886).

   Valve-era amps are voicing references only: their topologies are translated into JFET parts with published values. No
   valves and no class D in the hardware.
2. **Verify the schematic in SPICE** (ngspice): AC responses, transient nodes, the loop's stability and margins.
3. **Make the plug-in a component-level simulation of that netlist.** Nodal networks with trapezoidal companions, Newton
   solves for the junctions, tables where a solve is exact and expensive.
   - **No behavioural shortcuts.** A tanh "power stage" becomes a long-tailed pair; sag math becomes an RC supply; a fitted
     EQ becomes the real tone stack.
   - **The one plug-in-only convenience** is the cab simulation. The hardware has an analog cab-sim line out.
4. **Check the plug-in against SPICE node by node,** and keep the comparison in CI. Hanwell's goldens hold the whole circuit's
   speaker response within 0.5 dB of ngspice; its tone stack + Master is within 0.18 dB over 54 settings.
5. **Use captures only as a final sanity check** of voicing, never as the source of a fit.

## Hardware rules that the simulation respects

- **Every pot ≤ 100k.** Capacitors are scaled to match, which sounds identical. High-voltage digital pots (36 V, 5k–100k,
  256 steps) can then replace them for preset recall without changing the circuit. The UH-20's stack is the original scaled
  by 1/10 in R and 10 in C, driven through 1/10 of the source resistance, so its transfer is unchanged.
- **Two outputs:**
  - a speaker output (class AB into a real cab);
  - a line out with an analog cab sim, stereo where the amp has stereo effects.

  With no cab plugged in, a switched jack puts in a reactive dummy load, so the power amp's interaction and the line-out
  sound stay the same.
- **Tolerances are part of the design.** LEDs binned to about ±50 mV Vf, 1% resistors, 5% film capacitors. The plug-in is the
  nominal centre of the band. Each built unit is checked against the plug-in with stepped sines, to within about 1 dB and a
  few % THD.

## Why

The goal is a real amp that can be published and built, not a plug-in that only sounds right. Simulating the real netlist
makes the plug-in's behaviour at extreme settings physical: blocking, sag, oscillation and rail clipping all come from the
circuit, and SPICE can arbitrate any disagreement.

It also makes the QA meaningful. A failing check points at a part or a value, not at a fudge factor.

## Where the techniques fit

| Technique | Its role in a netlist simulation |
|---|---|
| Oversampling, ADAA, polyBLAMP | numerical methods for simulating the netlist without aliasing; none of them changes the circuit |
| Zero-delay feedback | the loop as the circuit has it: without a delay the hardware doesn't have |
| Gain staging, the Clip character, realistic sag | design rules for the circuit itself, each a real network |
