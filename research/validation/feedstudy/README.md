# Coaxial feed for a monopole on a box

## Experiment and models

[Bhattacharya, Long and Wilton](https://doi.org/10.1109/TAP.1987.1144172)
measured a 60 mm rod of radius 0.8 mm on a 100 mm metal cube. They put
it at the center of the roof and 51.5 mm toward one corner. We use the
[same sixteen readings](../../../compatibility/validation/evidence/box.csv)
from Burke's replot, at eight frequencies per mounting.

The [NEC-2, OpenNEC and Antsolve comparisons](../../../docs/accuracy.md)
use the original models. The following calculations test assumptions
in the Antsolve feed model. The explicit 3D line is research code.

The [earlier Antsolve calculation](../bond/README.md) drives a 7.5 mm band
at the foot of an open tube. In the [new calculation](method.md)
a continuous pin runs through the roof into a nominal 50 Ω air line.
We solve for the current on both conductors, the tube, the box and the
780 mm square ground sheet. We read voltage and current at the roof.
We also refine the tube and close its tip. The original connector
dimensions and calibration plane are unknown.

## Comparison with the measurements

These are means of the absolute **complex** errors. Both representations
use the same readings and solutions, with impedance in Ω and admittance
in mS. Bold marks the smaller error in each comparison.

| Mounting | Band, mS | Coax, mS | Band, Ω | Coax, Ω |
|---|---:|---:|---:|---:|
| Center | 8.157 | **7.098** | 7.569 | **6.018** |
| Offset | **1.533** | 1.721 | 5.273 | **5.039** |
| Both | 4.845 | **4.409** | 6.421 | **5.528** |

At **1,140 MHz**, the graph puts the center susceptance at zero.
The [explicit coax calculation](sweep.csv) still gives +12.18 mS.
Its first change of sign in the sampled range falls between 1,160
and 1,180 MHz.

| Mounting | Measured, mS | Band, mS | Coax, mS | Coax error, mS | Coax error, Ω |
|---|---:|---:|---:|---:|---:|
| Center | 44.5 + j0.0 | 40.28 + j13.28 | 41.61 + j12.18 | 12.51 | 6.49 |
| Offset | 20.1 + j6.2 | 18.93 + j7.42 | 19.24 + j8.13 | 2.12 | 4.82 |

The measured impedance magnitudes are about 22 and 48 Ω. The same
impedance error produces a much larger admittance error at the center,
since $|\Delta Y|=1000|\Delta Z|/(|Z_1|\,|Z_2|)$ in these units.

## Controlled changes at 1,140 MHz

The first three rows of this table have identical mesh outside the feed
opening except for the indicated tip. They isolate the two physical
changes from the change of mesh. Each subsequent row varies one
assumption from the continuous-pin case. All entries are in mS.

| Model | Center | Offset |
|---|---:|---:|
| [Band, open tube](band.csv) | 40.68 + j12.26 | 18.90 + j7.34 |
| Band, closed tip | 41.14 + j11.06 | 19.02 + j7.09 |
| Continuous pin, closed tip | 41.61 + j12.18 | 19.24 + j8.13 |
| [Narrow pin, 1.6 mm shoulder height](controls.csv) | 43.03 + j9.51 | 19.71 + j7.64 |
| Full-radius pin, tip raised 1.6 mm | 40.60 − j4.07 | 20.05 + j4.56 |
| Full-radius pin, 1,050 mm sheet | 42.58 + j11.32 | 19.38 + j8.31 |
| Continuous pin, finer mesh | 41.64 + j12.27 | 19.17 + j8.29 |

The lower mean admittance error in the sweep combines several changes.
At the center, closing the tip lowers susceptance by 1.20 mS,
then the coax raises it by 1.12 mS. The change of feed alone moves
both susceptances farther from the readings at this frequency.
Changing the width of the closed-tip voltage band from 1.875 to 15 mm
moves the centered susceptance from 11.92 to 10.15 mS.

Separating resistance and reactance helps distinguish two changes
of the same physical size. The pin mostly adds reactance. A longer
rod raises both components. These shifts are in Ω from the continuous
pin with the 60 mm rod.

| Change | Center, ΔZ | Offset, ΔZ |
|---|---:|---:|
| Expose 1.6 mm of half-radius pin, keep tip at 60 mm | +0.02 + j1.58 | +0.03 + j1.55 |
| Keep the full pin radius, raise tip to 61.6 mm | +2.25 + j8.92 | +3.32 + j7.86 |

The [local magnetic energy estimate](protocol.md#expected-effect-of-exposing-a-narrow-pin)
gives +1.59 Ω for the added reactance of the narrow pin. In the
longer-rod calculation both susceptances fall below the readings.
We have no evidence that the actual rod exceeded its stated height.

The [mesh refinement](method.md#controls-at-1140-mhz) moves admittance
by 0.105 mS at the center and 0.174 mS at the offset position. Changing
the sheet to the [other published dimension](sources.md) leaves both
susceptances high. The discrepancy persists under the numerical and
fixture controls with the original 60 mm tip height.

## Reference plane and measurement precision

A lossless 50 Ω line preserves reflection magnitude for any length.
A matched line with loss can only reduce it. For an unknown linear
passive connector shared by the two mounts, a [distance between
the two loads](sources.md#mapping-a-pair-of-loads-through-a-passive-connector)
can only decrease. We kept all model outputs and measurements at their
original planes. Each count is the number of comparisons that violate
the indicated condition.

| Allowed change per measured component | Lossless matched line | Matched line allowing loss | Shared passive connector |
|---|---:|---:|---:|
| ±0.05 mS | 16 of 16 | 5 of 16 | 7 of 8 pairs |
| ±0.50 mS | 13 of 16 | 4 of 16 | 1 of 8 pairs |
| ±1.00 mS | 10 of 16 | 2 of 16 | 0 of 8 pairs |

The table holds the nominal coax calculation fixed. At 1,140 MHz
we also [let each computed component vary](sources.md#allowance-for-reading-a-graph)
by the larger of its mounting’s two component shifts under refinement.
Even then a lossless delay needs a measured allowance of at least
1.40 mS at the center and 1.50 mS at the offset. The shared connector
test stops excluding that explanation at just 0.28 mS.

The allowances illustrate sensitivity. No instrument error bars were
available. [Two readings of the original paper](readings.csv) differ
by as much as 7 mS at 1,100 MHz and by up to 1 mS at 1,200 MHz.
Neither the original reference plane nor identical connectors at both
mounts could be verified. The evidence leaves the cause unresolved.

See the [separate square-sheet experiment](york.md) for a larger
transition effect on a thicker tube. The [reproduction instructions](method.md#reproduce)
include an offline replay, the power checks and a comparison with
an independent rotationally symmetric solver.
