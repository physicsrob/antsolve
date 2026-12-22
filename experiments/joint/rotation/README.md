# Does turning the antenna change the answer?

Turning a dipole, two reflectors and a dielectric sphere together changed
the predicted heat by 39 parts per million. A gradient changed by 40 ppm.
The culprit was the choice between equally short triangle edges. Averaging
those choices removed the dependence on orientation in this test.

This calculation came **after** the [blind comparison](../README.md).
The [original search](../surface/design.csv), the [reserved predictions](../surface/fine.csv)
and the [independent answers](../reference/README.md) are preserved.

## Move the whole experiment together

[Rotate](study.py) the apparatus 180° about $(1,2,-2)/3$ and translate by
$(110,-70,150)$ mm. Move the physical voltage drive, motion axis, observation
points and look directions too. Undo the rotation on vector fields. The far
field also needs a factor $e^{-jk\hat n'\cdot t}$ to undo the change of
phase origin for translated distance vector $t$ and rotated direction
$\hat n'$. Separately reverse the order of the reflectors in the input.

The test uses a 300 MHz dipole with two square metal sheets of different
sizes. The dielectric has relative permittivity $2.2-0.3j$. Its 20
triangles are deliberately equilateral. We compare the same discretization
in both frames. An intentionally coarse sphere makes symmetry errors easy
to reproduce.

Use relative Euclidean norms for fields and relative magnitudes for scalars.
A scalar derivative probe combines feed reactance in Ω, 30 times the real
part of one far-field component in V and heat in µW. Differentiate with
respect to translation of the sphere along the original x axis. The
arbitrary weights exercise three different paths through the same solve.

## Why a tie matters

The six interactions between distinct bodies changed by less than
$3\times10^{-14}$ of the peak entry in each block. The dielectric's own
matrix changed by $2.47\times10^{-6}$ of its peak. Its
[singular integrals](../integrals/README.md) use a square collapsed onto
a triangle. Each choice of collapse vertex gives the same exact integral
but different quadrature nodes at finite order.

The [implementation](../../../antsolve/solvers/joint/_triangles.hpp) chooses
the vertex opposite the shortest edge. For sides tied within a relative
$10^{-12}$, give each choice equal weight. This costs a second rule on
isosceles panels with two short sides and a third on equilateral panels.
Other shapes keep a single rule. The smooth part of the matrix already
uses a symmetric rule.

Measure the largest entry change relative to the largest entry of the
original matrix at each order. Also compare the unrotated result with
order 36 of its own method. That second check distinguishes repeatability
from convergence. It cannot establish absolute accuracy.

| Outer order | Rotation, original | Rotation, corrected | Change to order 36, original | Change to order 36, corrected |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 381 ppm | < 0.000001 ppm | 5,982 ppm | 5,973 ppm |
| 8 | 12.0 ppm | < 0.000001 ppm | 12.2 ppm | 10.6 ppm |
| 12 | 2.47 ppm | < 0.000001 ppm | 1.62 ppm | 0.42 ppm |
| 24 | 0.164 ppm | < 0.000001 ppm | 0.087 ppm | 0.0017 ppm |

The [first run](before.csv) uses the wheel from `72a0da0`. In the
[repeat](after.csv), the largest relative change for any solved quantity
was below $9\times 10^{-12}$. The
[regression test](../../../tests/joint/test_integrals.py) also cycles
triangle vertices and checks the material derivative.

The [exterior field test](../../../tests/joint/test_fields.py) exposed a
second dependence on vertex order. Cycling the indices of each triangle
in a square sheet changed the local field. On electrically long panels
the smooth remainder of the near-field integral still varies rapidly
near a source. We average the three choices of apex and add two Gauss
nodes per coordinate. A direct $96\times96$ integral of the electric
and magnetic field kernels checks a point 0.2 m above a 1 m square,
with a second observation just 2.5 mm above it for the numbering check.
The [radiation limit](limits.csv) still agrees with extrapolated local
fields to $6.5\times10^{-11}$ relative.

## Repeat the design decision

Use the [same search](../../../examples/place_block.py) without supplying
the volume results to the optimizer. The [new steps](surface/design.csv) give 6.548115 mm
of travel. This differs from the original by 0.000125 mm, well below
the precision justified by the mesh. Repeat both checks at the exact new
position. The [finer surface mesh](surface/design-fine.csv) gives
+4.486460 Ω and the [volume calculation](reference/design-fine.csv) gives
+4.477712 Ω. The largest [metal](reference/design-metal.csv),
[sampling](reference/design-sample.csv) or volume refinement changes
the latter by 0.003235 Ω, below the 0.02 Ω limit.

All [14 lossy comparisons](surface/comparison.csv) pass the same
[protocol](../reference/protocol.md). The largest difference, 0.479%,
is the response of the radiated field to translation. The
[primary mesh](surface/fine.csv) and [axial](surface/axial.csv),
[metal](surface/metal.csv) and [solid](surface/solid.csv) refinements
keep their original geometry, feed and electrical resolution.
The three primary surfaces all use the smaller, symmetric 12-point
rule for near fields. The long-panel change above leaves it unchanged.

| Heat at 1 V peak | Nominal | Reserved |
| --- | ---: | ---: |
| Extinction less scattering | 28.22424 µW | 28.65683 µW |
| Inward flux in air, order 10 | 28.22612 µW | 28.64653 µW |
| Inward flux in air, order 16 | 28.22432 µW | 28.65682 µW |
| [Volume loss](../reference/fine.csv) | 28.21138 µW | 28.67670 µW |

In both cases the order-16 flux is closer to the heat inferred from
the same currents. Adding that flux to radiated power recovers the port
work within the 0.1% budget. This check has a limit. In the separate
[lossless test](leakage.csv) on 108 triangles, the two calculations
agree on about 10.9 nW of [spurious heat](../power/README.md).

We repeated the [empty-interface test](air/comparison.csv) with the
original [refinements](air/measure.csv) and [displacements](air/moves.csv).
The reflector's effect on the permittivity slope differed from the
independent calculation by 0.0876%, with a combined spread of 0.2908%
against the 0.300% limit. The corresponding motion derivative differed
by 0.274%, with a spread of 0.645% against a 1% limit. Omitting the
direct reflector-to-solid interaction made these predictions miss by
96.67% and 62.80%.

The [disk](disk.csv), [sphere](sphere.csv) and [tilted reflector](offset/comparison.csv)
contain triangles with tied short edges. Scattering and its radius slope
on the finest disk differed from the series by 0.899% and 0.928%.
With 320 panels enclosing the same volume as the analytical sphere,
the largest nonzero differences were 0.192% for the values, 0.302%
for material derivatives and 0.413% for distance derivatives. All four
[tilted dipole comparisons](offset/results.csv) passed. The largest
difference was 0.752% in impedance against a 1% limit.

The original isolated polygonal tubes and the rectangular Gray-Hoverman
reflector had no tied short edges. We kept those measurements.

## Reproduce

From the source checkout with the [surface dependencies](../../../docs/dielectrics.md),
run the following commands in a fresh output directory.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.joint.rotation.study --out "$out/after.csv"
python -m experiments.joint.power.study > "$out/leakage.csv"
python -m experiments.joint.fields.study > "$out/limits.csv"
python -m experiments.joint.air.study --run "$out/air"
python -m experiments.joint.metal.disk --write "$out/disk.csv"
python -m experiments.joint.solid.study --write "$out/sphere.csv"
python -m experiments.joint.offset.study > "$out/tilted.csv"
python -m experiments.joint.offset.assess "$out/tilted.csv"
~~~

The air, disk and sphere studies also need SciPy. Use the [placement and comparison
commands](../surface/README.md#reproduce-in-a-fresh-directory) to repeat
the two numerical methods. The lossy reference placements are unchanged,
so the [original volume tables](../reference/README.md) apply directly.
For a quick check of all the recorded decisions, run `make check-joint-evidence`.
