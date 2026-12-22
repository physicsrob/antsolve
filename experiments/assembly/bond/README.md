# A passive bond between a tube and a conducting roof

**Doubling the radial intervals around the hole changed the seam
current by 2.08% even though the antenna balanced power for every
combination of drive voltages.** It took two more doublings to bring
the shift below the [0.5% budget](protocol.md).

With a 1 V drive starting 22.5 mm above the roof, the original mesh
and the [earlier calculation](../../physics/bond/README.md#exchange-with-a-separate-dipole)
agree within 0.4 parts per million on seam current, input admittance
and transfer impedance. Both use the same octagonal conductor and
idealized source.

| Roof rings | Raised admittance (mS) | Current through the rim (mA) | Transfer impedance (Ω) |
| --- | ---: | ---: | ---: |
| [3](bonded.json) | 28.250 + j7.602 | 35.106 + j8.365 | 9.8787 − j7.4564 |
| [6](rings.json) | 27.968 + j8.129 | 34.720 + j9.010 | 9.8731 − j7.4524 |
| [12](rings12.json) | 27.882 + j8.280 | 34.603 + j9.195 | 9.8715 − j7.4512 |
| [24](rings24.json) | 27.854 + j8.329 | 34.565 + j9.254 | 9.8710 − j7.4509 |
| [3, lifted rod](lifted.json) | 0.107 + j2.603 | 0 | 6.9281 − j5.7007 |

Refining from 6 to 12 rings still moved admittance and seam current
by 0.60% and 0.61%. From 12 to 24 rings the shifts fell to **0.193%
and 0.197%**. Transfer impedance changed by 0.0051% and magnetic
circulation by 0.197% on that last step.

With three roof rings, lifting the rod changed the complex transfer
impedance by **27.74%**. Independently [doubling the axial intervals](foot.json)
in the first 7.5 mm of the bonded rod shifted these four quantities
by less than 0.01% on the three-ring roof. The
[finer roof study](displacement.md) repeats this axial test.

## What is connected?

The [fixture](model.py) uses a 60 mm open-ended tube of radius 0.8 mm
on a 100 mm cube at 1,140 MHz. The hole in the roof shares its eight
edges with the tube. Each edge carries an independent signed electric
current. In the [installed metal equation](../../../antsolve/solvers/joint/metal.py)
each basis function spans both triangles meeting at that edge. The
disconnected control lifts the tube by 10 mm, leaving **both rims
open**. The older lifted example filled the hole.

The cube rests on an infinite perfect conductor. We include all the
triangles of the antenna and its reflection below the plane in a
free-space solve. All drives point along +z and their images have the
same sign. Each [independent body](model.py) uses a connected, open
surface mesh. One factorization gives three sets of currents. Two
drive spans start 22.5 and 37.5 mm up the tube. The third sits at
the midpoint of a parallel 60 mm dipole 75 mm off axis, with its
bottom 15 mm above roof height. Each voltage acts uniformly over 7.5 mm
of continuous metal. Measure currents on the physical side alone.

For transfer, hold the second rod voltage at zero and invert the
admittance submatrix of the first rod drive and the dipole. The
installed operator fills reciprocal blocks by transposition. To check
the absolute value in both directions, compare with the
[ordered-pair calculation](../../physics/bond/exchange.csv) that uses
mirror symmetry and integrates the two directions separately.

## Check the fields across a cut

The [current checks](observations.py) integrate the roof current
inward and the tube current upward along each joint edge. An edge
midpoint suffices for a linear shape. A second cut crosses the rod
2.652 mm above the roof. For the bonded tube, the difference between
the outgoing current at that cut and the incoming current at the rim
equals the integrated surface divergence between the cuts.

On the second cut, integrate the [magnetic field](../../../antsolve/solvers/joint/fields.py)
around an octagon of circumradius 2.4 mm, counterclockwise from above.
Sample the electric field through its interior, splitting the quadrature
at the rod perimeter. No sample lies on metal. For peak phasors with
exp(+jωt), Ampère's law gives

$$
\oint H\cdot d\ell=I_{\rm cut}+\frac{jk}{\eta}\int E_z\,dA.
$$

On the original mesh, the cut current is $35.03514+j8.35610$ mA and
the magnetic circulation is $35.02659+j8.35092$ mA. Integrating $E_z$
accounts for the difference to within 0.42 parts per million of the
largest terminal current. The disconnected case provides a useful
control. No metal crosses the contour, yet the magnetic circulation
is $2.5863+j25.5336$ µA. Displacement accounts for all of it.

The much smaller displacement term on the connected rod **was sensitive
to the first axial refinement**. Doubling the bottom intervals changed it from
$-8.56-j5.18$ to $-3.27-j4.57$ µA, a 53% change. Circulation changed
by only 0.0043%. The law checks the total current, which is dominated
by conduction here.

The [follow-up on displacement current](displacement.md) kept the same
aperture and separately refined the roof and the rod near the cut.
The last local bisection shifted the complex displacement by 0.43%.

The circulation test checks consistency between the fields and currents.
The [preselected comparisons](protocol.md) also refine each side of
the seam because this identity can hold on a poorly resolved mesh.

## Account for combinations of drives

For complex port voltages $u$, accepted power is $u^\dagger G u/2$
with $G=(Y+Y^\dagger)/2$. A separate triangle rule integrates the
current moments with outgoing phase. Project onto the transverse
plane and integrate over the upper hemisphere to obtain the radiation
matrix $R$ in the same convention. The [evidence checker](check.py)
requires positive Hermitian forms for $G$ and $0.001G\pm(R-G)$.
Together these bound the power discrepancy by 0.1% for every drive
combination.

The weakest combination on the original mesh accepts **22.14 nW** for
a voltage vector of norm 1 V. Forming that current combination first
and integrating its radiation gives the same power to the displayed
precision. Discarding interference between the drive contributions
overstates radiation by **392,000 times**. The [record](bonded.json)
also repeats the source rule with 6 × 6 instead of 4 × 4 points per
triangle, and the hemisphere with 16 × 48 instead of 12 × 32 directions.

## Scope and reproduction

This source-checkout experiment tests a perfectly conducting seam
and an exact image construction. It provides no connector model,
contact impedance, or inference of connectivity from geometric
intersections. The [earlier measurement discrepancy](../../physics/bond/README.md)
remains open. The integration routines share techniques with the
earlier solver, and these tests leave tube polygon and distant mesh
resolution fixed.

From the checkout root, the first command needs only the standard
library. To regenerate the data use NumPy, PyTorch, SciPy and a C++17
compiler. The solver caches operator blocks under `.build/bond` by
mesh, wave number, quadrature order and source code. For a single
calculation add `--case bonded` to the study command.

~~~sh
python -m experiments.assembly.bond.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.assembly.bond.study
python -m experiments.assembly.bond.check .build/bond
~~~

The checker prints the original mesh misses separately and requires
the last refinement to meet the original limits. Add `--require-initial`
to reproduce the failed three-ring refinement check.

The JSON records use SI units and store complex values as pairs of
real and imaginary parts. Rows and columns follow the two rod spans
and then the receiving dipole. The fourth radiation column is the
weakest drive combination formed before integrating the currents.
