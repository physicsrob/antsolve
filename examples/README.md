# Antenna examples

After [installation](../README.md#install-and-run-the-optimizer), run
the commands in the tables from `examples/`. The [quarter-wave vertical](vertical.nec)
is a small first deck. Use `antsolve vertical.nec -o vertical.out`
and [read the report](../docs/worked-examples.md#read-a-nec-2-report-and-its-numerical-results).
The deck lets the wire touch perfect ground. With `PerfectGround()` in the
[Python design API](../docs/design.md), the whole wire must stay above the plane.

## Wire and antenna designs

The first three scripts use [Martin Steyer’s 70 cm Yagi, DK7ZB](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm).
Keep them together. Open the [original geometry](yagi-dk7zb.nec) and
[rounded redesign](yagi-default.nec) in a NEC-2 editor to compare the cuts.
`yagi-default.nec` matches the [redesigned cut list](../docs/yagi.md#cut-list). The
[`yagi-redesign.nec`](yagi-redesign.nec), [`yagi-robust.nec`](yagi-robust.nec)
and [`yagi-margin.nec`](yagi-margin.nec) decks belong to the
[tolerance study](../docs/tolerances.md), which starts from a separate
redesign made in compatibility mode.

| Task | Command |
| --- | --- |
| Improve the rear rejection of a [14-element Yagi](../docs/yagi.md) | [`python yagi_rejection.py`](yagi_rejection.py) |
| Find the [two most sensitive cuts](../docs/tolerances.md) | [`python yagi_tolerances.py`](yagi_tolerances.py) |
| Quick optimizer check (one run each, SciPy 1.14+ for COBYQA) | [`python yagi_search.py --repeats 1`](yagi_search.py) |
| Keep the spacings and [trim three elements](#trim-a-70-cm-yagi) | [`python trim_yagi.py`](trim_yagi.py) |
| Change the boom length and check the predicted gain | [`python yagi_spacing.py`](yagi_spacing.py) |
| Optimize [five dimensions across a band](#yagi-optimization) | [`python optimize_yagi.py`](optimize_yagi.py) |
| Sweep a dipole and compare both solvers | [`python dipole_sweep.py`](dipole_sweep.py) |
| Size a [loading coil](../docs/series-loads.md) | [`python tune_loaded_dipole.py`](tune_loaded_dipole.py) |
| Find the [impedance at the shack](#routed-doublet) | [`python routed_doublet.py`](routed_doublet.py) |
| Change the beam with [saved factors](../docs/ngf.md) | [`python restart_array.py`](restart_array.py) |
| Model a [physical gap and a jacket](../docs/insulation.md) | [`python insulated_dipole.py`](insulated_dipole.py) |
| Calculate [line impedance and jacket loss](../docs/line-parameters.md) | [`python insulated_pair.py`](insulated_pair.py) |

For the [five-run comparison](../docs/yagi.md#what-gradients-bought-us),
run [`python yagi_search.py --repeats 5`](yagi_search.py) with the default solver.
The reported medians come from [`data/yagi_default.json`](data/yagi_default.json).
That file records optimizer trials and timings. To check the final designs
at all 41 frequencies, run [`python yagi_rejection.py`](yagi_rejection.py).

To change the design frequencies, edit `TARGET_MHZ` in `yagi_rejection.py`.
The final check uses 41 evenly spaced frequencies from the lowest to the
highest target, including both endpoints.

To check rear rejection independently, run both decks in Antsolve and
Fortran NEC-2. At each frequency, find the strongest horizontal response
between 90° and 270° inclusive. Subtract its gain in dB from the gain at 0°.
For each solver, compare the two designs’ lowest differences across the band.

## Three-dimensional surface models

These examples need a C++17 compiler on Linux or macOS. Keep the
`feeder_*.py` scripts together with `insulated_doublet.py`. On the
ladder-fed doublet, use `--clearance-mm 300` to move the wall or
`--wire-factor 4` to refine the wire beside it.

| Task | Command |
| --- | --- |
| Read common current at 8 m on an [insulated feeder beside a wall](../docs/insulated-doublet.md) | [`python ladder_fed_doublet.py`](ladder_fed_doublet.py) |
| Compare insulation thickness and wall clearance | [`python insulated_doublet.py`](insulated_doublet.py) |
| Move a [metal support](../docs/assemblies.md#a-ladder-line-beside-a-support) | [`python feeder_clearance.py`](feeder_clearance.py) |
| Compare [ladder-line routes past a pipe](../docs/installations.md) | [`python feedline_routes.py`](feedline_routes.py) |
| Move the mast on a [three-element Yagi](../docs/installations.md#a-three-element-yagi-on-a-mast) | [`python installed_beam.py --refine`](installed_beam.py) |
| Check a [welded tee](bonded_mount.py) against a separated mast | [`python compare_mounts.py`](compare_mounts.py) |
| [Search for buildable cuts](../docs/installed-yagi.md) and [verify the worst match](verify_installed.py) | [`python optimize_installed.py --refine > search.json`](optimize_installed.py) |
| [Refine that cut with gradients](../docs/installed-yagi.md#refine-the-cut-with-gradients) for the separated mast at +70 mm | [`python trim_installed.py --verify`](trim_installed.py) |
| Add metal supports to the 14-element Yagi | [`python yagi_mast.py --refine`](yagi_mast.py) |
| Compare [coax routes under a finite roof](../docs/roof-coax.md) | [`python roof_coax.py --refine --detour-mm 40`](roof_coax.py) |
| Measure [power entering the soil](../docs/feeder-site.md) | [`python feeder_soil.py`](feeder_soil.py) |
| Predict [detuning and wall heating beside a bare feeder](../docs/feeder-site.md) | [`python feeder_wall.py`](feeder_wall.py) |
| Position a [dielectric block](../docs/dielectrics.md) | [`python place_block.py`](place_block.py) |
| Check whether two blocks act independently | [`python two_blocks.py`](two_blocks.py) |
| Model a [telescoping joint](../docs/tube-junctions.md) | [`python tube_junctions.py step`](tube_junctions.py) |

Keep the example directory together. For the full cut search and
verification, see [batch commands](../docs/installed-yagi.md#reproduce-the-search-and-checks).
Distances use metres unless labeled in mm. NEC frequency cards take MHz and the design API
takes Hz. Voltages are peak values and powers are time averages.

## Trim a 70 cm Yagi

Suppose the holes in the boom are already drilled. Can you trim three elements for SWR below 2:1 and at least 7 dBi of forward realized gain across 420–450 MHz? For this group of commands, start at the repository root.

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

## Dipole sweep

The field requests sample E 10 cm from the feed and gain along +x.
At 300 MHz both methods give 2.18 dBi broadside. The 50 Ω SWR is about
2.4:1. Gain uses accepted power, so it excludes mismatch.

## Series loading

A 40 cm dipole above a perfect plane takes about 63 nH at 300 MHz.
The 2 Ω coil dissipates 0.3283 mW. Integrated radiation accounts for
the remaining 8.7317 mW. Keep the coil fixed during [mesh selection](../docs/meshing.md).

## Routed doublet

Two bare wires run 100 mm apart from the shack to separate antenna terminals. Both bend at 11 m above soil. The drive is at the shack, so the reported impedance includes the feed line. The two currents can differ in magnitude, allowing the model to capture common-mode radiation.

At 7.1 MHz, splitting each of the 49 requested segments in two changes the input impedance by **41.26 Ω with NEC-2** and **0.09 Ω with Antsolve**. Keep the drive width and wire endpoints fixed. For a separate straight doublet in free space, [check the power around the bends and drive](../docs/solver-interface.md#shared-measurements-and-mesh-checks).

To check a change in line spacing, [compare the resistance with
integrated radiation](../docs/diagnostics.md#checking-a-change-in-a-design)
on the same antenna in free space.

## Yagi optimization

Vary three lengths and two spacings on a fixed mesh. Optimize mean
forward realized gain at 290, 300 and 310 MHz. Rechecking on 69
segments gives a rise from 5.84 to 7.78 dBi with Antsolve and 5.95 to
7.78 dBi with NEC-2. The antenna loses about 0.7 dB at 290 MHz even
as the mean improves.

## Array restart

Save the two dipoles with `WG` and use `GF` twice with the same
solver. Changing the second feed phase from +90° to −90° swaps the
gains along +x and −x.
