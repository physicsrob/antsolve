# Which way does the 15 mm slope go?

**Increasing the wire-to-plate spacing increases the reactance.**
A circular tube facing the finite square gives about
$44.66+j833.5$ Ω/m. The [focused 24 × 24 line-and-triangle calculation](../reflector/gap-focus.csv)
is 0.63% lower in reactance slope. The [rim-only grid](../reflector/gap-mesh.csv)
with the same cell count is 56% low. At 16 × 16 the error can reverse the sign.

Use the [common dipole](../../../research/physics/first-experiment.md)
at 299.792458 MHz in air. Keep the 1 mm radius, 500 mm long open tube,
the uniform 1 V peak rise over the middle 500/21 mm of continuous metal,
and the 500 mm square foil. Omit the cube. Move only the plate to
$x=-d$ with $d=15$ mm, leaving 14 mm between the conductors.
Positive motion is away from the wire. All values below concern this
local derivative for perfectly conducting metal.

## Why two grids disagree

In the [original mixed model](mixed.csv) the derivative of the vector
potential term nearly cancels the derivative of the charge term.
The two contributions use the **same solved currents**. The grid affects
them unequally. Each number below is in Ω/m.

| 16 × 16 cells | Vector part of $\partial_d X$ | Charge part | Sum | [Triangle tube and plate](triangle.csv) |
| --- | ---: | ---: | ---: | ---: |
| Rim grading | +4,830.2 | −4,846.2 | −16.0 | −27.0 |
| Also grade under the wire | +6,548.1 | −5,723.0 | +825.1 | +813.4 |

The last column rebuilds the [all-triangle system](../plate/) at
$d\pm0.125$ mm and takes the centered difference of the impedances.
It uses an inscribed octagon with 26 axial intervals. Both signs survive
the change from line to tube, with relative power imbalance below
$7\times10^{-14}$ at all four positions. This coarse tube checks the
sign change. Its focused value still differs by 2.4% from the fine
round-tube result.

On the finest round-tube grid the same terms are +6,608 and −5,775 Ω/m.
A 1% error in each term could change the small difference by almost 15%
if the errors reinforce each other. Compare both terms on successive
meshes when the derivative is the design objective.

## A separate calculation

The [reference](method.md) uses an exact circle, independent axial
and circumferential currents, rectangular rooftop functions on the plate
and a Gaussian integral for the interactions. The [plate study](ladder.csv)
varies transverse rows ($y$) and longitudinal rows ($z$) separately.
Here $u=\sin(\pi i/N)$ for centered row indices $-N/2$ to $N/2$.
The focused grid uses $y=250u|u|$ mm and $z=250u$ mm. Rim grading
uses $250u$ mm along both axes.

| Focused grid | $Z$ (Ω) | $\partial_d Z$ (Ω/m) |
| --- | ---: | ---: |
| 48 × 48 | 0.32995 + j12.8869 | 44.647 + j833.533 |
| 64 × 48 | 0.32997 + j12.8857 | 44.651 + j833.616 |
| 64 × 64 | 0.32997 + j12.8915 | 44.656 + j833.473 |

With 64 axial functions per amplitude and two positive harmonics,
the two successive complex slope changes sum in magnitude to 0.225 Ω/m
(0.027%). Raising the Gaussian order from 12 to 16 and the axial
sample count from 512 to 768 together moved the last slope by less
than $10^{-8}$ Ω/m. Residual bias may exceed these observed changes.

## What the plate must resolve

A useful length scale follows from the [infinite wire pair, Fig. 2](https://arxiv.org/pdf/2305.11827#page=2).
Reflect the tube in an infinite conducting plane. The two opposite
currents have equivalent filament positions at
$b=\sqrt{d^2-a^2}$ on either side, for radius $a$. At the plane their
magnetic fields add. The axial return density per ampere is
$-b/[\pi(y^2+b^2)]$, placing 50.07% within $|y|<15$ mm.
That idealization suggests where to insert rows. It cannot predict the
port of a finite antenna. Even with the finite tube, replacing only
the square by an [infinite plane](image.csv) gives
$76.54+j922.54$ Ω/m. The opposite-drive image pair uses diameter
spacing $d/a$ and converts its slope by $1/a$.

[Add eight transverse intervals](local.csv) to the same 16 × 16
rim-graded rectangular sheet. Split one interval on each side into
five, leaving all other cuts fixed. Measure the axial current crossing
$z=0$ within $|y|<15$ mm per feed ampere. Negative means return current.

| Where the extra cuts go | In-phase strip current (A/A) | $\partial_d X$ (Ω/m) |
| --- | ---: | ---: |
| None | −0.2834 | +680.09 |
| At the two outside edges | −0.2834 | +680.18 |
| Under the wire | −0.5009 | +838.91 |

The rectangular functions give a positive slope even on this coarse grid.
Both discretizations underestimate the slope when there are too few
rows across the induced current. The 48.8 mm interval next to the wire
drops to 9.75 mm in the last row. Relative power imbalance stays below
$1.4\times10^{-8}$ throughout the local study.

## Which refinements still matter?

Start again on the focused 24 × 24 rectangular grid with 32 axial
functions and angular orders 0–2. The slope is $44.59+j833.91$ Ω/m.

* Bisecting cells within $|y|<62.5$ mm changes the reactance slope by
  +1.23 Ω/m. Bisecting along the wire within $|z|<216.5$ mm changes
  it by −1.87 Ω/m. The three remaining regions each move it at most
  0.15 Ω/m. Refining both directions at once can hide these changes.
* At fixed plate resolution, doubling the axial count changes the slope
  by 0.026 Ω/m and adding the third harmonic changes it by less than
  0.000002 Ω/m. Suppressing all positive harmonics lowers the reactance
  slope by 1.66 Ω/m. Summing absolute complex changes for the five plate
  regions and two tube refinements gives 3.38 Ω/m (0.40%).
* [Centered differences](shifts.csv) on a smaller fixed mesh miss the
  analytic derivative by 35.8, 8.94 and 2.24 ppm for steps of 0.5, 0.25
  and 0.125 mm. That checks differentiation within one discrete model.

For a new antenna, refine across the projected conductor and along it
separately. Inspect the strip current and repeat the slope calculation.
This test covers one symmetric placement. It gives no universal cell
width for an offset wire, a crossing, a contact or a plate of finite
thickness.

## Reproduction

From the checkout root, use NumPy and SciPy. The two triangle tables
also need a C++17 compiler with OpenMP. The mixed model needs PyTorch.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.clearance.test_clearance
python -m experiments.physics.clearance.study .build/clearance --table local --table shifts
python -m experiments.physics.clearance.study .build/clearance --table ladder --table image
python -m experiments.physics.clearance.study .build/clearance --table mixed --table triangle
```

Omit the table flags for a single run of all six tables. The [study](study.py)
uses full plate cell counts before mirror reduction, $n$ axial basis
functions per amplitude, angular order $m$, and distances in metres.
In the convergence table `order` selects the Gaussian contour rule
and `axial` counts tube quadrature points. Impedance is in Ω, its
slope and both slope components in Ω/m. Each control uses the
[peers](peers.py) in this repository. Only the mixed rows reuse the
earlier line model.
