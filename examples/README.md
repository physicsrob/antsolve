# Antenna examples

For the [14-element Yagi on the front page](../docs/yagi.md), run `python yagi_rejection.py` from this directory. The script starts from [Martin Steyer’s design, DK7ZB](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm), prints dimensions in millimetres, then checks the rounded design across 430–440 MHz. You can also open the [original geometry](yagi-dk7zb.nec) and [redesign](yagi-default.nec) in a NEC-2 editor.

The [quarter-wave vertical](vertical.nec) is a complete NEC-2 input file. From this directory, run `antsolve vertical.nec -o vertical.out` to compute the feed impedance and radiation pattern at 144, 146 and 148 MHz. See the [NEC-2 interface](../docs/worked-examples.md#read-a-nec-2-report-and-its-numerical-results) for access to the numerical results.

Run these commands from this directory with an [installed copy of Antsolve](../README.md#install-and-run-the-optimizer). The [tolerance study](../docs/tolerances.md) reuses `yagi_rejection.py`. The [site examples](../docs/feeder-site.md) share the antenna in `feeder_clearance.py`. Keep each group together when copying the scripts.

| Question | Command |
| --- | --- |
| Can I suppress a Yagi’s rear lobes on the same boom? | [`python yagi_rejection.py`](yagi_rejection.py) |
| Which dimensions matter most if my cuts are off by 1 mm? | [`python yagi_tolerances.py`](yagi_tolerances.py) |
| Can I improve a Yagi while keeping its element spacings? | [`python trim_yagi.py`](trim_yagi.py) |
| How does the match to 50 ohms change across a band? | [`python dipole_sweep.py`](dipole_sweep.py) |
| What size loading coil would tune a short dipole? | [`python tune_loaded_dipole.py`](tune_loaded_dipole.py) |
| What impedance reaches the tuner through a bent line? | [`python routed_doublet.py`](routed_doublet.py) |
| Is a longer Yagi boom worth it? | [`python yagi_spacing.py`](yagi_spacing.py) |
| Can I tune a Yagi for three frequencies at once? | [`python optimize_yagi.py`](optimize_yagi.py) |
| Can I reverse an array's beam without rebuilding the antenna? | [`python restart_array.py`](restart_array.py) |
| Where should I put a dielectric block to change the match? | [`python place_block.py`](place_block.py) |
| How much does a metal support beside the ladder line change the match? | [`python feeder_clearance.py`](feeder_clearance.py) |
| How much power enters the ground below the feeder? | [`python feeder_soil.py`](feeder_soil.py) |
| How does a finite wall beside the ladder line affect the feed? | [`python feeder_wall.py`](feeder_wall.py) |
| Which matters more, insulation thickness or distance to the wall? | [`python insulated_doublet.py`](insulated_doublet.py) |
| What does a contacting jacket change on a dipole with a real air gap? | [`python insulated_dipole.py`](insulated_dipole.py) |
| How does spacing change impedance and heat on a pair of insulated wires? | [`python insulated_pair.py`](insulated_pair.py) |
| Can I add the effects of two separate dielectric objects? | [`python two_blocks.py`](two_blocks.py) |

Geometry uses metres. NEC frequency cards use MHz and the design API uses Hz. The examples use peak voltages and report time-averaged power.

## Compare two insulated wires

[Run the pair example](insulated_pair.py) with `python insulated_pair.py`.
A 0.1 mm air gap separates the jackets at the closer spacing. Compare
the two impedances, the change per millimetre and the heat in each
jacket. The [line model](../docs/line-parameters.md) describes a uniform
pair. Use the [routed doublet](#routed-doublet) for a finite bare feeder.

## Place a dielectric block

An 80 mm cube can slide 10 mm toward a dipole in front of a reflector.
[`place_block.py`](place_block.py) uses the slope of the reactance to
choose each move. It reaches +4.50 Ω of added reactance at about 6.55 mm
on the design mesh. This [surface calculation](../docs/dielectrics.md)
requires a C++17 compiler on Linux or macOS.

## Put the antenna in its surroundings

Start with [`ladder_fed_doublet.py`](ladder_fed_doublet.py). It puts
the feeder beside a dielectric wall and calculates the change in
impedance at the tuner. Use `--clearance-mm 300` to move the wall or
`--refine` for a second mesh. Use `--wire-factor 4` to split only the
wire panels near the wall. See [the drawing dimensions and two
solutions](../docs/ladder-fed-doublet.md). The example requires a
C++17 compiler.

[`feeder_clearance.py`](feeder_clearance.py) follows the same copper wire
around four bends, applies voltage at the foot of the line and places an
isolated tube beside it. Try `--gap-mm 100` to move the tube or `--pec`
to remove conductor loss. For the 5% crossing, use
`python feeder_clearance.py --refine --gap-mm 4.44 --support-order 9 --pec`.
The coarse mesh misses it.

[`two_blocks.py`](two_blocks.py) measures the
effect of adding a second dielectric beside a dipole, with and without
the first block in place. Both examples use the same compiler as
`place_block.py`. Use `--refine` to run the larger meshes in the
[comparison](../docs/assemblies.md).

[`insulated_doublet.py`](insulated_doublet.py) puts a 0.5 mm jacket on
the copper arms, both sides of the line and the feed. It needs
`feeder_clearance.py` and `feeder_wall.py`. One backward pass gives
the change in reactance per millimetre of extra plastic and per millimetre
of wall motion. [Compare the predictions with two fresh solutions](../docs/insulated-doublet.md).

## Trim a 70 cm Yagi

Suppose the holes in the boom are already drilled. Can you trim three elements for SWR below 2:1 and at least 7 dBi of forward realized gain across 420–450 MHz? Run these commands from the source directory.

```sh
python examples/trim_yagi.py
cd examples
antsolve --compat yagi-trimmed.nec -o trimmed.out
```

<p>
<picture>
  <source media="(max-width: 720px)" srcset="../docs/figures/yagi-narrow.svg">
  <img src="../docs/figures/yagi.svg" alt="At 450 MHz, trimming the Yagi raises forward realized gain from 1.93 to 7.31 dBi and lowers SWR from 11.44 to 1.85 on a 50 Ω line. At 420 MHz it costs 0.8 dB. The patterns use equal incident power.">
</picture>
</p>

This Yagi has three vertical elements in free space. The forward direction is +x, toward the director. Both spacings are 140 mm. The model uses 2 mm diameter, perfectly conducting wires. The central 14 mm of the driven element spans the voltage source. The support and the feed line are absent. A lossless 50 Ω line sets the reference for mismatch.

| Element | Original length | Trimmed length | Remove from each end |
| --- | ---: | ---: | ---: |
| Reflector | 360 mm | 345 mm | 7.5 mm |
| Driven, including the feed | 340 mm | 320 mm | 10 mm |
| Director | 310 mm | 282 mm | 14 mm |

The [Python model](trim_yagi.py) lets PyTorch shorten each element by up to 40 mm in total. The optimizer sees only **420, 435 and 450 MHz**. Each step uses the default solver on the same 45 segments. L-BFGS maximizes mean forward realized gain in dBi with a quadratic penalty for SWR above 1.8. The penalty leaves room for rounding before the final 2:1 test. A backward pass differentiates the whole calculation, including the mismatch, with respect to all three optimization variables.

```python
excess = (swr - 1.8).clamp_min(0)
penalty = 10 * excess.square().sum()
loss = penalty - gain_dbi.mean()
loss.backward()
```

Round the three lengths to the nearest millimetre. The script checks both designs with the NEC-2 solver on 69 segments, every 1 MHz from 420 through 450 MHz. The [original](yagi-original.nec) and [trimmed](yagi-trimmed.nec) decks describe those same two antennas. Each requests a full azimuth cut every 5° at each frequency.

| Frequency | Original SWR | Trimmed SWR | Original realized gain | Trimmed realized gain |
| ---: | ---: | ---: | ---: | ---: |
| 420 MHz | 1.81 | 1.83 | 7.91 dBi | 7.08 dBi |
| 435 MHz | 4.93 | 1.08 | 6.24 dBi | 7.47 dBi |
| 450 MHz | 11.44 | 1.85 | 1.93 dBi | 7.31 dBi |

The table uses Antsolve’s unrounded results. We also ran both files through [Fortran NEC2DX](../docs/validation.md#a-complete-report-comparison). The trimmed design’s report matched on all **6,582 lines** outside the banner and timings. At every sampled frequency the trimmed antenna meets both targets of **SWR below 2:1** and **at least 7 dBi forward realized gain**. The improvement at the top of the band costs 0.83 dB at 420 MHz.

### Read the plot

NEC reports gain relative to accepted power. To include mismatch, set `ρ = |(Z − 50)/(Z + 50)|` with `Z` in ohms. Then `SWR = (1 + ρ)/(1 − ρ)`. Add `10 log₁₀(1 − ρ²)` to the forward power gain in dBi. The [figure generator](../docs/figures/generate_yagi.py) uses that correction for the sweep and plots field amplitude for equal incident power at 450 MHz. The two patterns share a scale. The white wires show the trimmed geometry at a separate scale.

To see what changes when you can also move the elements, try the [five-variable optimization](#yagi-optimization) on a different Yagi. To explore the effect of height, use the [20 m dipole](../docs/worked-examples.md#raise-a-dipole-over-soil).

## Dipole sweep

Both methods run one parsed NEC deck at 280, 300 and 320 MHz. The `NE` request measures the electric field 10 cm from the feed. The `RP` request looks broadside along +x.

At 300 MHz both methods give **2.18 dBi** broadside, while the standing wave ratio on a 50-ohm line is around **2.4**. Gain uses the power accepted by the antenna. Feed mismatch is a separate consideration.

## Series loading

The 40 cm horizontal dipole sits 25 cm above a perfectly conducting plane. Its capacitive input suggests about **63 nH** of series inductance at 300 MHz. The coil model includes 2 ohms of resistance.

Hold the coil fixed while `optimize_mesh` varies the cuts along the arms and across the feed. The 21-segment solution is within the requested tolerance. The largest change in impedance or linear gain across its checks is 0.03%.

The antenna accepts 9.0600 mW at the feed. The upper-hemisphere field integral accounts for 8.7317 mW of radiation and the winding resistance dissipates 0.3283 mW.

## Routed doublet

Two bare wires run 100 mm apart from the shack to separate antenna terminals. Both bend at 11 m above soil. The drive is at the shack, so the reported impedance includes the feed line. The two currents can differ in magnitude, allowing the model to capture common-mode radiation.

At 7.1 MHz, splitting each of the 49 requested segments in two changes the input impedance by **41.26 Ω with NEC-2** and **0.09 Ω with Antsolve**. Keep the drive width and wire endpoints fixed. For an additional check on a lossless feeder, [measure power at each end](../docs/solver-interface.md#shared-measurements-and-mesh-checks).

The function `layout(arm_m=10.0, spacing_m=0.1)` accepts tensors. Widening the line by 1 mm on the original cuts lowers the predicted resistance by 0.196 Ω with Antsolve. The [gradient and power check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#would-a-wider-feed-line-raise-the-resistance) shows how to check that prediction independently in free space.

## Yagi spacing

Both gaps on either side of the driven element increase from 20 to 21 cm. The local slope predicts a 0.039 dB increase in forward gain. Solving again gives 0.016 dB. The front-to-back ratio falls from 9.93 to 9.14 dB. The gradient predicts the effect of a small step and the new solve checks the step you took.

## Yagi optimization

Start with the same three vertical elements in free space. Vary all three tip-to-tip lengths and the two spacings independently. Keep the wire radius at 1 mm and the feed span at 20 mm.

PyTorch's L-BFGS optimizer maximizes mean forward realized gain in dBi at 290, 300 and 310 MHz. At each frequency, multiply the linear gain toward the director by the fraction of incident power accepted from a lossless 50-ohm line, then convert to dBi.

Antsolve uses 45 fixed segments throughout the search. Check the initial and tuned designs again with 69 segments. On those new cuts the mean rises from **5.84 to 7.78 dBi** with Antsolve and from **5.95 to 7.78 dBi** with NEC-2. The tradeoff shows up at 290 MHz, where the antenna loses about 0.7 dB. The three samples give no guarantee between frequencies.

## Array restart

`WG` saves the two dipoles and their factored matrix at one frequency. Read the file with the same solver that wrote it, then use `GF` for two different drives. Changing the second feed from +90° to −90° swaps the gains along +x and −x. The script checks this symmetry and removes its temporary files when it finishes.
