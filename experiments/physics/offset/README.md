# How well does a line represent a wire at the edge of a reflector?

**The two predictions met all four targets.** For a tilted dipole reaching
past a square reflector, the simpler line model and the circular tube
model agree on the reactance slope to about **0.002 Ω/mm**. Both predict
a rise of about 1.06 Ω/mm when the plate moves away. The complex field
slope differs by 1.61%. This comparison extends the
[centered wire test](../clearance/README.md) to a case without the earlier
symmetries.

## What a millimetre means here

Keep the feed, dipole and phase origin fixed. Move the entire reflector
away from the wire along the negative $x$ axis. The gap $d$ is measured
from wire axis to plate. The wire surface starts 34 mm from the plate.
About 133 mm of the 500 mm wire projects past the rim. The antenna has
no dielectric in this test.

We compare the complex impedance at a fixed 1 V peak drive and the
two complex components of $F=r e^{jkr} E$ in one oblique direction.
The primes below denote slopes per millimetre of increasing $d$ at
35 mm. They include the change in current and the change in radiation
phase as the plate moves.

| Observable | [Line and triangles](../offset_line/README.md) | [Tube and rectangles](../offset_tube/README.md) |
| --- | ---: | ---: |
| $Z$ (Ω) | 12.0271 + j11.7221 | 11.9820 + j11.7103 |
| $Z'$ (Ω/mm) | 0.11443 + j1.06119 | 0.11488 + j1.06274 |
| $F_p$ (mV) | −362.175 − j1.140 | −362.116 − j2.033 |
| $F_q$ (mV) | −737.084 − j311.073 | −741.668 − j320.480 |
| $F_p'$ (mV/mm) | 22.705 − j1.615 | 22.734 − j1.583 |
| $F_q'$ (mV/mm) | 23.053 + j40.187 | 22.967 + j41.023 |

The line calculation differentiates the coupled equations, then checks
the slopes by centered differences. The tube result uses centered
differences at ±0.125 mm. Doubling that step changes the field slope by
0.0245%. For this tilted dipole both polarizations receive direct wire
radiation. Over 99% of the squared field difference and of the squared
field-slope difference comes from $q$.

## How the comparison works

The [protocol](protocol.md) at `1d5efea` preceded both predictions.
The investigators committed their results separately in `9996b4b`
and `bd8fe62`. Each refined the wire and sheet
and checked its derivatives by moving the plate. The table below
uses the magnitude of a complex difference, combining both field
components in quadrature and dividing by the norm of the tube result.

| Quantity | Target | Difference | Line refinement | Tube refinement | Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| Impedance | 1% | 0.278% | 0.894% | 0.503% | Agree |
| Field | 2% | 1.186% | 0.768% | 0.360% | Agree |
| Impedance slope | 3% | 0.151% | 0.180% | 0.408% | Agree |
| Field slope | 3% | 1.611% | 1.707% | 0.901% | Agree |

The two refinement columns give the largest individual movement among
the checks marked `last=1` for each method. They measure local sensitivity
to the discretization. They are neither bounds on the remaining error
nor statistical confidence intervals. A result is unresolved if any
marked refinement exceeds the corresponding target.

## Where to spend the next mesh points

Both methods were most sensitive to the rim for impedance and field.
For the field slope the strongest changes came from the rim in the
triangle mesh and the interior $y$ spacing in the rectangular mesh.
Restricting the circular tube to angular means changed its field slope
by just 0.15%. The first angular harmonic reduced that difference below
0.00002%. The [close pair](../coupled/README.md) makes a different demand
on the wire.

This is a reason to keep the cheap wire in this configuration and test
the sheet both under the wire and near the edge. The methods share a
thin perfect conductor, the drive and the electric field equation. Both
could underresolve the same edge behavior. As a caution, summing the
individual line mesh changes on the line scale gives 1.50% in impedance
and 3.57% in the field slope. That sum would fail a stricter rule. The
[original test](protocol.md) uses the largest single change.

The line calculation radiates 0.00524% above the power accepted at
the port. The tube calculation has a fractional power mismatch below
$2\times10^{-11}$.
Both have much smaller power discrepancies than the differences in
their predictions of the complex field.

## Reproduce the comparison

[Line and triangle data](../offset_line/results.csv) ·
[Circular tube and rectangular sheet data](../offset_tube/results.csv) ·
[Computed decisions](comparison.csv)

Run the [comparison](compare.py) from the repository root with the Python
standard library. This reads the two predictions, checks the accepted
power against the impedance, recomputes all four decisions and compares
them with the saved table.

~~~sh
python -m experiments.physics.offset.compare
~~~

[All studies](../results.md) · [Research overview](../README.md)
