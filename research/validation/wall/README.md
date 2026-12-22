# Dipoles above a tank wall and a liquid

[Experiment 13](../liquid/README.md) used each dipole twice, over liquids
with different measured permittivity and conductivity. The original
comparison used an infinite volume of liquid under the wire. Here we
also solve for the reflection from a 2 mm wall touching the liquid.

## Protocol

Use all six [2013 calibration entries](../liquid/measurements.csv).
Keep the nominal lengths, horizontal 3.6 mm diameter tubes, perfect
metal, open ends and the uniform 2 mm drive. Hold the distance from the
tube axis to the **liquid** at 15, 15 and 10 mm for 835, 900 and 2450 MHz
respectively. The outside of the wall is 2 mm nearer the antenna.
The lossless wall has assumed relative permittivity 3.7, as in the
[separate cylindrical calculation](../liquid/tank.py). Both media are
infinite in the two horizontal directions. The feed hardware, end tuning,
tank edges and exact as-built lengths remain unknown.

* Use Antsolve's round tube above one half-space as a control. Insert the
  wall without moving the liquid or changing the drive. Score both
  absolute complex impedance and the body-minus-head change in impedance.
* Compare uniform circumferential current (order 0) against the independent
  global expansion on the same tube, with the wall absent and present.
  Then allow current to vary around each cross section. All reported
  predictions use order 2 on the fine mesh. A preliminary bare-liquid
  run with 12 panels per arm at 835 and 2450 MHz informed this choice.
* Use 12 and 24 panels per arm, graded toward the tips, and two and four
  panels across the drive. Raise the self interaction order from 10 to
  12 and angular spectrum order from 9 to 12. Also compare order 1 and 2
  on the fine wall mesh. Report discrepancies over all six cases.
* Check real power leaving through the air and through the liquid surface
  against work by the source. Include the evanescent contribution separately.
  Flag a relative imbalance above 0.00001, a negative component, or a change
  of more than 0.2 Ω on the last refinement for further investigation.

We already knew the measured impedances and the earlier global-mode
predictions. No dimensions, material values or reference planes are
adjusted to improve agreement.

## Measurements and predictions

The entries are feed impedances in ohms. The two Antsolve columns use
the same round tube. Only the first 2 mm of air next to the liquid
changes to wall material.

| MHz | Liquid | Measured | Liquid alone | Wall and liquid |
|---:|---|---:|---:|---:|
| 835 | Head | 52.39 − j2.06 | 44.55 − j7.23 | **47.16 − j0.55** |
| 835 | Body | 47.44 − j3.79 | 41.10 − j9.52 | **43.44 − j2.76** |
| 900 | Head | 50.78 − j1.99 | 43.13 − j7.75 | **45.74 − j1.31** |
| 900 | Body | 47.25 − j3.13 | 39.56 − j9.77 | **41.89 − j3.22** |
| 2450 | Head | 53.39 + j3.71 | 35.96 − j9.75 | **40.53 − j2.89** |
| 2450 | Body | 50.12 + j5.33 | 33.32 − j9.69 | **37.59 − j2.41** |

| Mean magnitude of the error | NEC-2 | OpenNEC | Antsolve wire | Antsolve tube | Antsolve tube and wall |
|---|---:|---:|---:|---:|---:|
| Six impedances, Ω | 12.01 | 12.01 | 13.75 | 13.71 | **8.20** |
| Three body-minus-head changes, Ω | 1.14 | 1.14 | 1.37 | 1.39 | **1.11** |

The first three columns use the [earlier wire models](../expanded/README.md).
All three account for the dielectric half-space. None of those inputs
includes a second medium between the antenna and liquid. The last two
columns isolate the effect of that medium. Each entry in the second
row compares two **complex differences** at the same frequency.

Adding the wall moves each impedance by 6.95–8.44 Ω. The errors decrease
in all six cases, but those at 2450 MHz are still 14.45 and 14.73 Ω.
The two liquid recipes give similar wall effects, so much of that
change cancels when we subtract the impedances. At 2450 MHz we measure
a reactance increase of 1.62 Ω and predict only 0.48 Ω. The advantage
of 0.03 Ω in the second row is small compared with the
[changes between calibration dates](../liquid/README.md).
An [ideal 50 Ω line](../reconstruction/feed-bounds.md) cannot account
for the full 2450 MHz error, even with arbitrary reference planes.

## Numerical controls

The table gives the largest discrepancy across the six conditions,
in ohms except for the power row.

| Check | No wall | With wall |
|---|---:|---:|
| Double the number of axial panels and raise quadrature orders | 0.0619 | 0.0587 |
| Uniform current around the tube against a separate global expansion | 0.0132 | 0.0119 |
| Uniform to second angular harmonic | 0.2506 | 0.1467 |
| First to second angular harmonic | — | 0.00284 |
| Relative difference between outgoing power and source work | 1.42 × 10⁻¹¹ | 1.59 × 10⁻¹⁰ |

In the wall model, 41–67% of input power crosses the upper face via
waves that are evanescent in air. Counting only the propagating part
would miss a substantial contribution. This is a net flux at the
interface. The calculation does not partition heating by layer.

## Reproduction

[Liquid only](no-wall.csv) and [wall and liquid](wall.csv) contain the
individual controls. The first command checks them with the standard
library. The other two regenerate the solutions with Antsolve. Run in
the repository root and use one BLAS thread.

```sh
python -S -m research.validation.wall.check
python -m research.validation.wall.predict --wall 0 > bare.csv
python -m research.validation.wall.predict --wall 2 > layered.csv
```
