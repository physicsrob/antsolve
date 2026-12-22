# Three ways to check the radiated field

**Reversing one magnetic sign changes the predicted field by 150%.**
That error can spoil reception even if each kind of current radiates
the expected power on its own. The [field check](study.py) compares the
complex field in two polarizations, including the relative phase
between the two sources.

## Prescribe the currents

Take a 120 mm square sheet with one diagonal edge current and an offset
tetrahedron with all six edge currents active. Both carry electric
current. Only the tetrahedron carries magnetic current. The
[script](study.py) fixes the vertices and complex edge coefficients,
so the measurements do not depend on how a matrix was assembled or
a feed was modeled. Use a 1 m wavelength in air. Observe along
$n=(2,-1,2)/3$ and retain the phase at the common origin.

## Compare the three measurements

1. **Radiation.** For each signed edge shape, integrate its current
   times $e^{jk n\cdot x}$ over the supporting triangles. Call the
   summed transforms of $J$ and $M/\eta$ respectively $U,V$. The
   [radiation calculation](../../../antsolve/solvers/joint/fields.py)
   gives $F=-jk\eta[U-n(n\cdot U)-n\times V]/(4\pi)$, with $F$ in volts.
2. **Exterior fields.** Evaluate the electric and magnetic fields at
   $r n$ by [integrating the potentials](../../../antsolve/solvers/joint/_fields.cpp).
   Multiply both fields by $r e^{jkr}$, then compare with $F$ and
   $n\times F/\eta$. For the last three radii, extrapolate to infinite
   distance with $(y_r-6y_{2r}+8y_{4r})/3$. This removes the first two
   inverse powers of distance.
3. **Reception.** For electric polarization $p$, illuminate from $n$.
   The arriving wave has $\eta H=-n\times p$ at the origin. Let $b_E$
   and $b_H$ be the tests of $E$ and $\eta H$. With electric and
   scaled magnetic coefficients $j,m$, check
   $p\cdot F=-jk\eta(b_E^T j-b_H^T m)/(4\pi)$.
   The ordinary transpose retains phase. We also deliberately use the
   opposite sign for the magnetic term.

The [relative differences](limits.csv) use the norm of a complex vector,
divided by the norm of its far-field reference. For reception we compare
both orthogonal polarizations together.

| Check | Electric field | Magnetic field |
| --- | ---: | ---: |
| 10 m | 2.72% | 3.02% |
| 320 m | 0.0852% | 0.0935% |
| 640 m | 0.0426% | 0.0468% |
| 1,280 m | 0.0213% | 0.0234% |
| Extrapolated, fraction | $6.43\times10^{-11}$ | $3.67\times10^{-11}$ |

The receive calculation differs from radiation by $5.67\times10^{-16}$
as a fraction. Changing the magnetic sign takes this to 1.499.

All three calculations use the same family of triangle sampling rules.
The exterior calculation integrates potentials and uses analytic
source moments near the triangles. The [focused tests](../../../tests/joint/test_fields.py)
also check the sheet against exact Fourier moments, a magnetic-field
jump across it, and both kinds of current against direct integration
of the point-source dyad. These checks exercise the field calculation
for known currents. Accuracy of the currents themselves requires
[separate tests](../../physics/results.md).

## Reproduce

Run from a source checkout with NumPy, PyTorch and a C++17 compiler.
The first command prints the [measurements](limits.csv).

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.joint.fields.study
python -m unittest tests.joint.test_fields
~~~
