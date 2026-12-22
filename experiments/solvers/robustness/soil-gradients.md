# Geometry derivatives near an image wire

The [RC2 survey](README.md#3-a-geometry-derivative-depends-on-wire-order)
found a cusp in the sideways motion of a straight dipole over soil. The
cause was the sign of a radius displacement in the Sommerfeld field. The
change below applies to the integrated `GN 2` wire correction in Antsolve.
NEC-2, point fields, explicit `KH` and the elevated plane-wave integral keep
their previous equations.

## Project the field on opposite sides

Write `d` for the vector from the image source center to a receiver,
`v` for the image source direction and `a` for the receiver radius.
Away from axial alignment, the two test rays are

```text
n = (v × d) / |v × d|
r±(t) = d − t v ± a n
```

Both preserve the axial projection and have squared length
`|d − t v|² + a²`. NEC's EFLD rule selects the higher ray. When the
vertical component of `n` passes through zero the choice switches. A
straight, horizontal wire has the same axial field on both sides, but
the first variation of the selected field can change sign.

[Antsolve](../../../antsolve/solvers/integrals/soil.py) averages the two
sampled corrections. This cancels terms odd in the displacement, preserves
the original reduced distance on both sides and keeps each ray's own
interpolation panels. It is a two-point approximation. The local cylinder
correction and the subsequent reciprocal average retain their existing
definitions. Differentiation follows the actual field calculation.

A virtual ray near the surface could leave the upper half-space. At each
source end let `h` denote the image separation in the vertical direction
before shifting and `b` the vertical drop of the lower ray. Form
`t = clamp(2(1 − b/h), 0, 1)`. The opposite ray has weight one half times
the product of `t²(3 − 2t)` over the two ends. Its weight and first
derivative vanish as it reaches the ground. It receives full half weight
if each clearance is at least twice the drop. This numerical safeguard
avoids extrapolating the table below the interface.

## Check the derivative and the field separately

On the survey's 50 cm dipole at 300 MHz, 5 cm above soil with εr = 13
and σ = 0.005 S/m, use four cuts per arm plus the 20 mm driven interval.
Both wire orders gave `76.74767 + j50.55977` Ω with a sideways derivative
below `1e-16` Ω/m. The magnitudes of the two one-sided differences fell
from 0.0361 to 0.00359 to 0.000349 Ω/m at steps of 10, 1 and 0.1 µm.
Moving the tip by 13 mm gave `17.6328 + j92.0436` Ω/m in both orders.
The centered difference at 10 µm differed from autograd by less than
`3e-6` Ω/m.

The [independent check](../../../tests/test_solver_soil_gradients.py)
uses two 40 mm wires with centers 60 mm apart along x, 10 mm apart
along y, each 50 mm above the same soil at 299.8 MHz. Rotate the second
wire to azimuth 0.5 radians and elevation 0.25 radians. Compare all nine
entries of the reflected mutual block by relative Frobenius norm. The
reference integrates axial line currents by spatial quadrature and
separate real propagating and evanescent axes. Increasing the spectral
order from 18 to 28 and the azimuth count from 64 to 80 changed this
block by less than `1.5e-10` in relative norm.

| Quantity | Original single ray | Opposite rays |
| --- | ---: | ---: |
| Reflected mutual block error | 0.1414% | 0.0294% |
| Azimuth derivative error | 0.2637% | 0.00635% |

These errors measure this particular geometry. Individual components and
derivatives can move either way. The inherited image-axis fallback, table
stencils and table-to-Norton transition remain piecewise. This change
does not establish smoothness across all their boundaries. It adds a
second field projection where the integrated soil table or Norton ray
contributes.

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    python -m unittest tests.test_solver_soil_gradients
```
