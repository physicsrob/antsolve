# Current on two parallel rods at 300 MHz

Morita and Faflick, [The Measurement of Current Distributions along
Coupled Antennas and Folded Dipoles](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1951-12.pdf#page=139),
*Proceedings of the I.R.E.*, December 1951, pp. 1561–1565, used a moving
loop in a slotted rod to measure the current. The second rod could
connect to the ground screen or to the generator. They interchanged
the feeds to measure both currents, with a charge probe as a reference.
The intensity and phase refer to a 1 V drive. The authors used the
dominant coaxial mode one wavelength back to define that voltage.
Compare the [earlier probe description](https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1950-08.pdf#page=84).

## Reconstruction and comparison plan

Use the three pairs for which the authors separate the currents.
They explain on p. 1565 that the second folded pair is unsuitable
for this separation. The open pairs are 250 mm and 500 mm tall.
The 250 mm folded pair adds a conducting bar across the tips.
The paper uses a nominal 1 m wavelength at 300 MHz. Use 40 mm centres
and a quarter-inch diameter for both rods. The slotted rod is treated
as a smooth one. Model the screen as an infinite perfect conductor by
reflection. A 2 V source in the complete image gives the 1 V upper
half. Use the current directly, and halve the full input impedance
when comparing with the measurements.

Give NEC2DX and OpenNEC 2.5.1 the same thin wires. Use one central
20 mm drive interval with 12 passive segments on each side for the
short rods and 24 per side on the long rods. Mirror the segmentation
of the driven rod on the passive one. Use two segments on each bar.
For a mesh control change 12 to 8 and 16 and scale 24 accordingly.
Read both complex leg currents from the report, interpolate linearly
between neighbouring segment centres and check the radiated power
independently by integrating the gain.

Use Antsolve's [round tubes](rods.py) with the same axes and drive
interval. Use the same number of side panels as the nominal wire
model, two on the drive, angular order 1 and a bend radius of two rod
radii on the folded pair. Check doubled panels, angular order 2 and
bend radii of 1.5 and 3 rod radii independently. All solvers use
perfect conductors. Change the full drive width to 10 mm and 30 mm
to check source sensitivity. Neither the slot and thread details
nor the connector and screen dimensions are known here. Keep all
main scores unchanged. Exclude the 3.55 Ω adjustment to a theoretical
calculation in Table I.

Use signed currents pointing **upwards** on both legs. Compare
the magnitudes of the half-sum (common per wire) and half-difference
(differential, driven wire first) in mA per volt. Retain complex data
to report phase-sensitive errors as well. Read at five interior
positions per pair. The values of βz in radians are 0.25, 0.50, 0.75,
1.00 and 1.25 on the short rods and twice those on the long ones.
Report mean absolute errors over the five heights of each experiment
as well as over all 15. These observations share a calibration.
The 15 values interpolate the original leg measurements from three setups.

Read the individual magnitudes and phases in Figs. 3, 5 and 8. The
scale of the derived data varies. At the feed of the short open pair,
the Table I experimental impedances give 1000/(2 |Zs|) ≈ 5.64 and
1000/(2 |Za|) ≈ 42.7 mA/V, consistent with the half-sum and
half-difference at the right edge of Fig. 4. On the long pair, Fig. 6
is instead near **1000/|Zs|** ≈ 3.32 mA/V. Fig. 9 on the folded pair
starts near **1000/|Zs|** ≈ 10.5 mA/V. Reconstructing the modes from
the original legs avoids relying on a common scale across those plots.
Check each raw driven-leg intercept against 1000/|Z1|. For the short
open pair the printed polar and rectangular forms in Table I differ
slightly. Use the polar magnitude, which matches the label on Fig. 3.

The measurements and charts were already known before computation,
and the three nominal Antsolve port impedances have been checked in a
setup run. No values from the charts set solver inputs.

## Reading the scan

Use the December 1951 issue from the link above (30,354,745 bytes,
SHA-256 `c5e9f07710972a3a201cd43dac5bec286731ee01d35fc7824b963181ec51f3c7`).
Render the original pages, including the margins.

```sh
pdftoppm -gray -r 200 -f 141 -l 142 IRE-1951-12.pdf rods
```

The [readings](readings.csv) give pixel coordinates counting from
(0,0) at upper left. Rod 1 is driven. Use the solid measured curves
and filled circles, interpolating between marks. Count βz increasing
**left** from the right edge, using the nearest ticks. The plots tilt
slightly. Columns for amplitude and the two phases can differ by
several pixels at the same βz. These are the approximate x intercepts
and scales. The recorded columns take precedence over this overview.

| PDF page | Figure | Pair | x at zero | x at left edge | βz at left edge |
|---:|---:|---|---:|---:|---:|
| 141 | 3 | Short open | 625–627 | 215–219 | π/2 |
| 141 | 5 | Long open | 1371–1372 | 943–945 | π |
| 142 | 8 | Folded | 1382–1384 | 952–956 | π/2 |

[probe.py](probe.py) records calibration ticks as triples of physical
value, left row and right row for each y axis. Interpolate the tick
rows at the selected column, then interpolate between those rows.
Combine the two original phasors before taking magnitudes. To gauge
reading sensitivity, allow three pixels either side of each picked
ordinate independently. For a phasor of magnitude A, the largest
magnitude change δA and angular change δφ on those intervals give a
bound δA + 2 A sin(δφ/2) on the complex change. Half the sum of the
two bounds applies to either mode. This exercise leaves the chosen
x and tick rows fixed. It cannot establish an uncertainty for the
original measurements.

The driven-leg readings at the gap were 46.19, 2.21 and 5.30 mA/V.
The impedances imply 45.87, 2.13 and 5.22 mA/V, respectively. The
endpoints merge with the axes. The discrepancy for the long pair is
3.05 pixels, just outside the three-pixel interior sensitivity study.
The replay checks the overall normalization to 10% to catch a factor
of two. No endpoint enters the 15 scored pairs.

## Comparison with measurements

Each entry is the mean absolute error of a **magnitude** in mA/V.
Each row for one antenna covers the same five electrical heights in
all three calculations. Bold marks the lowest value at the displayed
precision. [Individual readings](comparison.csv) and [calculated
complex leg currents](rods.csv) retain the numerical precision for
replay. The underlying measurements are less precise.

| Quantity | Rods | NEC-2 | OpenNEC | Antsolve |
|---|---|---:|---:|---:|
| Common | 250 mm, open | 1.66 | 1.66 | **1.60** |
| Common | 500 mm, open | **0.07** | **0.07** | 0.08 |
| Common | 250 mm, folded | **0.93** | **0.93** | **0.93** |
| Common | All 15 cuts | 0.89 | 0.89 | **0.87** |
| Differential | 250 mm, open | **4.46** | **4.46** | 9.50 |
| Differential | 500 mm, open | **0.90** | **0.90** | **0.90** |
| Differential | 250 mm, folded | 0.72 | 0.72 | **0.70** |
| Differential | All 15 cuts | **2.03** | **2.03** | 3.70 |

All three models underestimate common current at all 15 cuts.
Their ranking on this quantity is sensitive to the reconstruction.
The three-pixel sensitivity bounds reach 1.79 mA/V for the short
open pair, 0.34 for the long pair and 0.26 for the folded pair.
[Probe orientation](pickup.md) can also matter. A local field probe
can respond to the neighbouring rod. A solver's current integral
counts all the metal current around the circumference. The two
observations need not agree exactly.

Retaining phase and taking the mean of complex difference magnitudes
gives, in solver order, 1.17, 1.17 and 1.14 mA/V for common current.
For differential current these errors are 3.96, 3.96 and 5.07 mA/V.

### Dependence on drive current

On the short open pair, the measured input impedance magnitude is
21.8 Ω. Antsolve gives 17.08 Ω and the wires 19.56 Ω. At βz = 0.25,
the measured differential current is 41.95 mA/V and Antsolve gives
55.70 mA/V. Divide each by **its own** input current, multiplying by
the corresponding impedance magnitude. This leaves a dimensionless
ratio of 0.915 measured and 0.952 calculated. Across five heights
the mean absolute error is 0.018 for Antsolve and both wire solvers.
This accounts for much of the difference in the voltage-normalized
results.

The discrepancy in common current persists. At that same first cut,
the ratio of common current to input current is 0.148 measured and
0.085 calculated by Antsolve. The series resistance considered by
the authors on p. 1564 concerns the theoretical antisymmetric mode.
That change alone cannot correct the measured common-current profile
under a fixed voltage drive.

### Numerical controls

Over all three pairs, the largest change in **complex** common current
relative to each nominal calculation was 0.404 mA/V for either wire
solver on changing the number of segments, 0.035 mA/V on doubling
Antsolve's panels and 0.00036 mA/V on increasing the angular order.
Changing the bend radius moved the folded result by up to 0.0735 mA/V.
The drive-width controls changed the common currents by up to
1.11 mA/V in each wire solver and 0.0084 mA/V in Antsolve.

All nominal wire models balance power to 0.38%. With the 10 mm drive,
the two wire programs give up to **1.23 W radiated per watt accepted**.
This control changes both the drive width and the ratio of adjacent
segment lengths. It cannot isolate a physical feed-width effect.
The wire power check uses Simpson integration over a quadrant of the
sphere, with reflections in y and z. Doubling both angular steps
changes the ratio by at most 0.00021. Antsolve balances to better than
one part in a trillion across all 17 surface solves with a separate
power integral at order 12.

## Reproduce

The first two commands use only the standard library. The forward
calculation requires the [recorded Fortran build](../../../compatibility/fortran/README.md),
OpenNEC 2.5.1 in `ONEC`, the package and a C++17 compiler. Use one
BLAS and OpenMP thread. Write to a new path to preserve the evidence.

```sh
python -S -m research.validation.ladder.rod_check
python -S -m unittest research.validation.ladder.test_rods
out=$(mktemp -d)
python -m research.validation.ladder.rod_run "$out/rods.csv" "$BUILD" "$ONEC"
python -S -m research.validation.ladder.rod_check "$out/rods.csv"
```

The final command checks the nominal comparison to six decimals.
To inspect a changed build, use `--out "$out/comparison.csv"` and compare
it with the [archived table](comparison.csv) separately.
