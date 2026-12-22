# From metal currents to ground waves

Each column of the [ground transform](../../../antsolve/solvers/joint/_ground_modes.py)
answers one question. If this current coefficient is one ampere, how much
does the current contribute to each of the two polarizations of a particular
plane wave? The same transform feeds the reaction matrix and the power
calculation. It includes the physical heights of the sources, so waves
that decay rapidly in air can still matter on low conductors.

The [derivation](derivation.md) gives exponential moments for triangles
and straight tube sections, the circular Fourier series, and bounds on
angular sampling and panel omission. Smooth bends use Gauss quadrature in
arclength. The implementation retains the axial and hoop currents and the
quadratic mean correction on each panel.

At ground order 10, the largest scaled difference across the
[six controls](controls.csv) was **1.29 × 10⁻¹³**. The largest absolute
difference was **1.87 × 10⁻¹⁶ m**. Refining the independent quadrature
changed a reference by as much as **1.92 × 10⁻¹²**. These measurements
cover each basis function on selected rays. The subsequent spectral
integration, material reflection and power balance need separate checks.

## Checks before a solve

[Physical area tests](../../../tests/joint/test_ground_modes.py) compare
the spectral columns directly with two-dimensional surface integrals.
Further checks cover the zero-frequency limit, rigid translations, a
change from metres to millimetres accompanied by inverse wavenumber
scaling, both signs of the propagating vertical direction and the outgoing
Cartesian far field. A vertical square and tube test the attenuation
factor $e^{-2000}$ across each conductor. Each integral is finite even
though evaluating a growing endpoint factor in isolation would overflow.

The [control study](study.py) uses the same basis for each comparison.
It makes three independent checks of integration.

* The [two prescribed edge currents](../../assembly/ground/protocol.md)
  at 300 MHz use the earlier mixed analytic and Gaussian rule. Its outer
  orders are 20 and 32. This includes the tilted parallelogram.
* A four-face fan, a closed tetrahedron and a tube turning in two planes use
  direct surface integration with axial or triangle orders 24 and 40. The
  tube has a 4 mm radius, 5 and 8 mm turns, and angular order four.
  The reference samples 64 and 96 equally spaced angles. The direct tube
  calculation and production code share the geometry and current map.
* A 40 mm horizontal tube has radius 1 mm and lies 20 μm clear of the
  plane. A Bessel calculation below covers its 20 unknowns on one panel,
  with nine angular harmonics and evanescent parameters up to 10,000.
  This tests individual modes on a deliberately extreme geometry. It
  establishes no claim about integrating the entire spectrum at that gap.

For each wave take the maximum absolute difference over both polarizations
and all unknowns, divided by the largest reference magnitude on that wave.
The denominator has a floor of $10^{-10}$ times the largest magnitude on
the fixture. The [table](controls.csv) records the worst wave, the absolute
difference in metres, and the reference refinement calculated the same way.
The Bessel comparison has no reference quadrature to refine. The
[replay](check.py) requires reference changes below $10^{-7}$, transform
differences below $10^{-8}$ at orders 10 and 16 and below $10^{-6}$ at
order 6. It checks both the scaled difference and the absolute difference
divided by the fixture peak.

## Independent cylinder control

Take the wire tangent and horizontal propagation direction along +x, the
first transverse axis along +z, length $L$, radius $a$ and centre height
$H$. With $v=kuL/2$, the integral along the wire is $L j_0(v)$ for the
constant hoop shape and $2L j_1(v)/v$ for the axial bubble. Its limit at
zero is $2L/3$. These follow by integrating the two polynomials against
the plane wave and using [DLMF 10.49.3](https://dlmf.nist.gov/10.49.E3).

With this choice of axes the radial exponential depends on the cosine of
azimuth alone. The [angular identity](https://dlmf.nist.gov/10.35.E2)
gives $R_\ell=e^{-jk\mu H}I_\ell(-jk\mu a)$ for each cosine and zero
for the sines. Use exponentially scaled modified Bessel values, combining
the scaling with the centre attenuation. The two hoop projections are
$-\cos\phi$ and $u\sin\phi$. Products with each current harmonic therefore
select sums or differences of $R_{\ell-1}$ and $R_{\ell+1}$.

## Replay

The first check needs the standard library alone. The unit tests use the
normal surface dependencies, including a C++17 compiler. The study also
requires SciPy.

~~~sh
python -m experiments.field.modes.check
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest tests.joint.test_ground_modes
out=$(mktemp -d)
python -m experiments.field.modes.study "$out/controls.csv"
python -m experiments.field.modes.check "$out/controls.csv"
~~~

The first capture stopped at the 300 MHz controls because the earlier
calculation returned two arrays as a tuple. Reading the two polarizations
separately fixed the comparison. The five completed rows matched exactly
on replay.
