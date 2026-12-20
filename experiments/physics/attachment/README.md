# Does the box radiate too much because of how we recover its fields?

**No.** For the centered monopole, restoring the spreading current to the
far field changes the radiated/input power ratio from **1.030350 to
1.030343**. The solved terminal response itself violates reciprocity and
passivity. Keep the [wire–sheet warning](../../../necneo/solvers/accuracy.py)
and test the coupling equations before changing the field report.

This experiment follows the [junction design note](../../../research/physics/wire-surface-junctions.md).
It leaves both production solvers unchanged.

## One solution, four field calculations

[box.py](box.py) uses the [existing fixture](../../solvers/validation/cube.py)
from Burke's *NEC-5 Validation Manual*, §3.1, figs. 3.1.3–4
([edition and provenance](../../../compatibility/validation/README.md)).
A 60 mm rod of radius 0.8 mm stands on a 100 mm conducting cube on an infinite
perfect ground plane. Each drive applies 1 V peak over 7.5 mm of wire.
The raised drive starts 22.5 mm above the bond. We test conservation in
this idealized geometry, independently of the measured feed and finite plane.

| Position and drive | Patch centers | Split square | All local currents | All finite rectangles |
|---|---:|---:|---:|---:|
| Center, 1140 MHz, base | 1.030350 | 1.030350 | 1.030343 | 1.029779 |
| Center, raised | 0.985704 | 0.985704 | 0.985698 | 0.985157 |
| Corner, 1180 MHz, base | 1.015256 | 1.015256 | 1.015126 | 1.014211 |
| Corner, raised | 0.976177 | 0.976177 | 0.976038 | 0.975152 |

Each row uses identical solved currents throughout, with 16 wire intervals,
a 21 × 21 roof and 11 × 11 walls. We independently recover the
[stock field](../../../necneo/kernels/mixed.py) before replacing any moments.
The second column of results replaces the four split patches with the
[bilinear and signed radial currents](../../../necneo/solvers/contact.py).
The next also replaces the blended neighboring moments. The last integrates
each remaining uniform rectangle by two sinc factors. Each substitution
includes the PEC image and subtracts the previous contribution once.
The [wire tests](../../../necneo/solvers/surfaces.py) themselves apply the
local correction only to direct fields.

Power integrates both complex polarizations over the upper hemisphere.
Increasing the angular rule from 12 × 24 to 16 × 32 and the contact
quadrature from 8 to 12 separately changed these ratios by less than
$2\times10^{-12}$. The point results agree with the
[archived Simpson integration](../../solvers/modern/evidence/box-power.csv)
within $10^{-7}$.

## What fails before radiation is calculated?

- **Passivity.** Three voltage intervals start at 0, 22.5 and 37.5 mm.
  The minimum eigenvalue of $(Y+Y^\dagger)/2$ is −14.02 µS on the centered
  box. For its eigenvector with 1 V peak Euclidean norm, the system accepts
  **−7.01 µW** and radiates **+4.53 µW**. This small cancellation case
  rules out a repair by any far-field correction alone.
- **Reciprocity.** Swapping the first two drives gives
  $Y_{12}-Y_{21}=-1.578-j0.321$ mS, or 4.43% of the mean magnitude.
  [Reaction terms](reactions.csv) sum this gap using the transpose of
  the solved wire coefficients against each part of the electric rows.
  The direct wire block contributes effectively zero. Radial spreading
  contributes −0.373 mS to the real part, split patches −0.096,
  neighboring patches −0.634 and other patches −0.475. These are
  contributions at fixed currents. Changing a term would also change the
  solution.
- **An independent receiver.** Two elevated drives on the same rod give
  only 0.022% mismatch. Exchange drives with a separate vertical 60 mm
  center-fed dipole 75 mm away, starting 15 mm above roof height.
  [Transfer impedances](exchange.csv) differ by **4.33%** at the base
  and **1.345%** with the raised drive. Lifting the whole rod 10 mm off the
  box leaves **0.927%** for the raised drive. Removing the box and placing
  the original pair over the plane gives below $10^{-14}$. The mixed
  wire–sheet treatment has a measurable error even without a junction.
- **Error cancellation.** Refining only the walls from 7 × 7 to 15 × 15
  increases the base excess from 2.22% to 3.61% while the raised deficit
  falls from 2.21% to 0.88%. [Roof and wire controls](box.csv) also show
  why a single mesh or drive is insufficient.

## A passive rim with an exact answer

[cavity.py](cavity.py) independently assembles an axisymmetric Galerkin
electric field integral equation on both cylinders and both annular end
plates of an [ideal shorted coax](https://uspas.fnal.gov/materials/21onlineSBU/PILA/Lecture%203%20-%20Yakovlev.pdf#page=61).
The radii are 0.8 and 15 mm, length 60 mm, $kL=\pi$. For $e^{j\omega t}$
and 1 A peak at the lower rim, the exact interior fields are
$H_\phi=\cos(kz)/(2\pi r)$ and $E_r=-j\eta\sin(kz)/(2\pi r)$.
Exterior fields vanish.

A piecewise-linear hat carries total ring current along the meridian.
It continues through the corner onto the end plate as
$K_r=(r-b)/(2\pi r(b-a))$ for $a\le r\le b$
([Marasini, eqs. 8.22–23](https://pure.tue.nl/ws/files/3078573/200810844.pdf#page=152)).
The annular and cylindrical divergences integrate to +1 and −1 A.
Following the [body-of-revolution reduction](https://doi.org/10.1007/BF00382412),
we average the Green function over relative azimuth, extract the static
part with complete elliptic integrals and resolve each shared edge or
coincident panel with a change of variables.

| Axial panels per tube | Recovered current error | Tested tangential field | Interior field error | Radiation |
|---:|---:|---:|---:|---:|
| 8 | 1.223% | 12.58% | 1.419% | 9.76 µW |
| 16 | 0.344% | 3.79% | 0.306% | 617 nW |
| 32 | 0.077% | 1.41% | 0.077% | 38.7 nW |
| 64 | 0.015% | 0.78% | 0.019% | 2.42 nW |

The first error compares the smallest right singular vector, normalized
at the rim, to the exact nodal currents. We never invert at resonance.
The remaining columns apply the operator and field integrals to the
interpolated exact current. The weak field residual is the maximum
tested voltage divided by the hat integral and $\eta/(2\pi\,7.5\text{ mm})$.
Three interior probes compare $(E_r,E_z,\eta H_\phi)$ with the exact
mode by relative vector norm. At 64 panels two exterior probes stay
below 0.010% of the reference field. Radiation from a separate Bessel
integral matches real matrix power for complex test currents within
$3\times10^{-12}$ relative.

[Controls](cavity.csv) vary $b$ from 2 to 6 mm, radial mesh and quadrature.
Recovered current errors stay below 0.016% at 64 panels. Forcing zero
current at the lower seam while retaining the other nodal samples gives
6.03 mW leakage at $b=3$ mm. Collapsing just the inner cylinder onto its axis
while retaining the annuli gives 448 nW. Both deliberately break the
physical continuation.

**Next experiment.** Require a common electric formulation to pass the
separated dipole and sheet exchange test first. Then join the resolved
tube to a planar mesh and repeat with the drive away from the bond.
The cavity has no feed, angular crowding or corner placement. Its
success leaves the driven box and feed reference plane open.

## Reproduce

From the repository root with NumPy, SciPy and PyTorch, use one BLAS and
OpenMP thread. The contact warning is expected. The first command runs
the focused check. The second regenerates all four tables.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.attachment.study --check
python -m experiments.physics.attachment.study --write
~~~
