# A moving boundary inside a dielectric sphere

**A magnetic quadrupole resonance moves when the volume grid is coarse.**
On 40 cells across the sphere, the scattered power is 4.90% high and
the complex backscatter slope is off by **26.15%**. A gradient check
against a fresh displacement succeeds even on a mesh that gets the
imaginary slope's sign wrong.

This tests the [volume proposal](../../../research/physics/dielectric-volumes.md)
on the three layers in [Ilić et al., Fig. 8, p. 1458](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=7).
Use their 900 MHz frequency, radii 40, 70 and 100 mm, and relative
permittivities 2, 4 and 6 from the center out. We illuminate the sphere
with a plane wave so an independent spherical solution is available.
The paper's nearby helical dipole and its feed remain a separate test.
The scattering values below all come from our calculations.

## What does moving the middle interface change?

Let $F$ be the complex backscattered field divided by incident field
after removing the outgoing spherical wave factor. Increase the 70 mm
radius $R$ while holding the core and outer radii fixed. This replaces
some of the outer material by the middle material. A [spherical-wave
calculation](radial.py) gives $F=-52.95-j70.46$ mm and
$dF/dR=2.100-j3.804$ mm/mm. Its scattering cross section divided by
the projected area is 5.26984.

The [Cartesian calculation](cartesian.py) uses exact
[volume fractions](geometry.py) and their shape derivatives in every
intersected cell. We give each cut cell different normal and tangential
permittivities. Each field component is constant within each voxel.
The errors below are complex differences in magnitude divided by the
magnitude of the reference, or absolute relative error for power.

| Cells across | Scattering error | Error in $F$ | $dF/dR$ (mm/mm) | Slope error |
| ---: | ---: | ---: | ---: | ---: |
| 12 | 16.04% | 109.65% | 6.267 + j2.570 | 175.27% |
| 16 | 16.71% | 69.60% | 6.847 − j1.407 | 122.39% |
| 24 | 10.35% | 34.10% | 4.742 − j3.683 | 60.88% |
| 32 | 6.82% | 20.94% | 3.718 − j3.990 | 37.49% |
| 40 | 4.90% | 14.53% | 3.214 − j4.025 | 26.15% |

For all five grids extinction and scattering agree within
$2.1\times10^{-11}$ relative. On 12 and 24 cells across, [fresh solves](shape.csv)
at ±10 µm reproduce the discrete slopes within $4\times10^{-7}$
relative. [Tightening quadrature](tight.csv) from 8 to 10, angular order
from 12 to 16 and GMRES tolerance from $10^{-10}$ to $10^{-12}$
changes both slopes by less than $3\times10^{-11}$ relative.

## Where the error lives

The magnetic quadrupole coefficient $b_2$ crosses the real axis at
**863.26 MHz** in the lossless spherical solution. The same phase
crossing in the [projected outgoing fields](crossings.csv) lies between
906 and 916 MHz on the 12-cell grid, 886 and 902 MHz on 16, and
870 and 886 MHz on 24. At 900 MHz the finest and coarsest of these
grids thus put this partial wave on opposite sides of the crossing.

* [Outgoing amplitude](modes.csv). On 40 cells across, the complex
  discrepancy has magnitude 12.80 mm. The contribution from $b_2$ alone
  has magnitude 13.23 mm. Subtracting that complex contribution leaves
  1.04 mm from everything else combined.
* [Displacement](shape.csv). On 24 cells across, the error in $dF/dR$
  has magnitude 2.645 mm/mm. The quadrupole contributes 2.707 and the
  rest together 0.063. Their phases cause partial cancellation.
* [Detuned control](detuned.csv). At 450 MHz on the same 24-cell grid,
  the errors fall to 1.39% in scattering, 2.90% in complex amplitude
  and 10.99% in slope.

## What changing the interface rule buys

In [rules.csv](rules.csv), `tensor` uses the normal harmonic and
tangential arithmetic means. `arithmetic` changes only the 70 mm cut
cells to arithmetic in every direction. On 24 cells across this moves
the 900 MHz slope error from 60.88% to 60.86%. Using arithmetic
everywhere (`scalar`) gives 59.34% but raises the scattering error to
15.23%. Assigning just the 70 mm boundary by center sampling (`snap`)
keeps a similar amplitude error and **loses the derivative** between
cell crossings.

Give only the middle shell a loss term by setting $\epsilon_r=4-j0.2$.
The exact normalized absorption is 0.22433. The 24-cell tensor solution
gives 0.25687, 14.51% high, even though incident work balances
scattering plus heat to $7\times10^{-13}$ relative. This loss is our
added test condition.

**Next calculation.** Test linear intra-cell currents and a mesh fitted
to each boundary against the same $b_2$ crossing and shape slope.
Keep the uniform-volume calculation as a test for smoother materials.
The present evidence isolates the angular component and rules out
integration tolerance and the local averaging choice as sufficient
explanations. It cannot separate field order, cubic grid bias and
geometric error at the *other* boundaries.

## Reproduce

[Equations and checks](method.md) include the curved cell volumes and
the reciprocal derivative. From the checkout root with NumPy and SciPy,
the first command after thread settings runs the focused checks. The
other commands write CSV to standard output.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.layers.test_layers
python -m experiments.physics.layers.study
python -m experiments.physics.layers.study --grids 12 24 --tight --rules tensor --cases clear
python -m experiments.physics.layers.study --mhz 450 --rules tensor arithmetic --cases clear
python -m experiments.physics.layers.modes
python -m experiments.physics.layers.modes --crossings
python -m experiments.physics.layers.modes --displace 12 24
~~~
