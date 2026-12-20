# How much does a nearby dielectric change the field at a source?

A uniform grid of polarization currents works well for the 80 mm cube in the
[first experiment](../../../research/physics/first-experiment.md). Keep this
[volume formulation](../../../research/physics/dielectric-volumes.md) for media
whose properties vary inside. For one homogeneous body with a narrow gap,
the [boundary solver](../boundary/) can spend its resolution right beside
the source. These are research results in free space.

## Start with a known answer at the source

Place a point dipole outside a sphere of radius 40 mm and relative permittivity
$2-0.2j$. Compute the complex electric field returned to the dipole and its
derivative with respect to real permittivity. These probe the reaction that
changes antenna loading. The reference is the [spherical wave series](method.md#point-dipole-reference)
at 299.792458 MHz. Both the dipole and the observation point sit on the
positive $z$ axis. The two polarizations are along $z$ and $x$.

| Gap | Cells per diameter | Axial field error | Transverse field error | Axial slope error | Transverse slope error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 34 mm | 16 | 0.36% | 1.60% | 0.11% | 2.02% |
| 34 mm | 32 | 0.06% | 0.57% | 0.31% | 0.79% |
| 10 mm | 8 | 27.17% | 20.01% | 27.19% | 16.88% |
| 10 mm | 24 | 1.73% | 0.48% | 1.75% | 1.02% |
| 10 mm | 32 | 0.42% | 1.01% | 0.50% | 1.30% |

**Check the target quantity on multiple grids.** Some [errors](data/dipole.csv)
grow on refinement. A fine grid for a given wavelength can still be coarse
relative to the separation. A point dipole has no port or wire radius, so
this check isolates the dielectric response.

## Cross-check a cube two ways

A 1 V/m peak plane wave travels along $+z$ with electric field along $x$.
For the same lossy material the [32³ volume solve](data/cube.csv) scatters
17.134 nW and absorbs 519.126 nW. The independent
[PMCHWT boundary solve](../boundary/cube.csv) with 2,304 unknowns gives
17.129 and 518.905 nW. The volume solve uses 98,304 unknowns with an FFT
and reuses its interactions when the material changes.

The [scattered field](data/proximity.csv) at 34 mm from the face center agrees
within 0.05% in vector norm. At 1 mm the discrepancy reaches 4.94%.
[Refining only the nearby boundary](../boundary/proximity.csv) to 2,544
unknowns cuts that discrepancy to 0.14%. The volume field itself changes
0.13% there from 24³ to 32³ and 0.90% near the corner. Tightening the field
quadrature changes these results by less than $4\times10^{-8}$ relative.

**The corner remains unresolved.** At $(41,39,39)$ mm, the difference
from the [locally refined boundary](../boundary/corner.csv) with 2,376
unknowns shrinks from 2.39% on 32³ to 1.50% on [48³](data/corner.csv).
The 2,088-unknown boundary at order 10 gives a 1.58% discrepancy on 48³.
The last step from 40³ to 48³ still moves the
volume field by 0.46%. Treat these as disagreements between discretizations.
Neither calculation supplies an exact corner field.

**Power balance misses some large errors.** On a 4³ grid, [inward flux](data/flux.csv)
at 160 mm radius agrees with volume loss to $7\times10^{-13}$ relative.
[Omitting the local depolarization term](data/controls.csv) raises absorption
84% while still balancing extinction against absorption plus scattering to
$2\times10^{-16}$. Removing the imaginary part of the self interaction
instead causes a visible 0.053% imbalance. Keep both conservation and
independent reference tests.

## Where volume currents earn their cost

For a cube with graded permittivity and loss, two solves give all 8,192
material derivatives of one polarized scattering intensity on a 16³ grid.
A [centered directional difference](data/gradient.csv) agrees within
$1.3\times10^{-9}$ relative. The slope changes 0.41% from 8³ to 16³.
[PyTorch autograd](data/autograd.csv) on 4³ agrees componentwise within
$2.4\times10^{-15}$ of the peak derivative, including a case with air cells.

The hardest [plane-wave sphere](data/sphere.csv) has $ka=1.3$ and
$\epsilon_r=5-0.05j$. At 32³ the interface tensor still misses Mie absorption
by 2.99% and scattering by 2.30%. Errors for $2-0.2j$ are 0.26% and 0.23%.
Test higher-order volume currents and better boundary cells before relying
on the harder case. The [three-layer study](../layers/README.md) tests
moving an interface through the grid and finds a displaced resonance.

## Reproduce

From the checkout with NumPy, SciPy and PyTorch installed, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.volume.test_volume
python -m experiments.physics.volume.study --output experiments/physics/volume/data
```

Use `--only dipoles` for the near-source table alone. The two largest corner
grids run separately with `python -m experiments.physics.volume.corner`,
which prints CSV. See [the derivation and coupling interface](method.md)
for signs, normalization and checks.
