# Two materials at finite contrast

The [measured loop](README.md) tests a physical fixture. The volume
integral for the change due to a small perturbation around air tests
the two material inputs separately. Neither isolates the field at a
boundary between materials with very different permittivities.

## Geometry and quantities set before calculation

Use a 60 mm cube centered on the origin. Divide it through the center
at x = 0, with relative permittivity $2.1-j0.02$ on the negative side
and $10-j0.2$ on the positive side. The real parts follow the measured
loop specimen. The size and small losses are chosen for this numerical
test of scattering and heat, without the conductor or feed.

At 1 GHz illuminate the cube along +z with a 1 V/m peak plane wave
polarized along x, then y. In the first case the incident electric
field is normal to the internal face. In the second, it is tangential.
Use the solver's wave speed and impedance for both calculations.
Compute the following separately for each polarization.

* Extinction from the work done by the incident wave, checked against
  the complex field in the forward direction.
* Scattering integrated over the whole sphere, with a quadrature check.
* Absorption from the volume integral of the actual material loss,
  compared with extinction minus scattering in the surface formulation.
* Complex vector fields in the six Cartesian and eight diagonal
  directions. Compute the norm of the difference over all 42 complex
  components, divided by the norm of the reference. Avoid divisions by
  a null in any one direction.

Use the existing [volume integral equation](../../../experiments/physics/volume/method.md)
on a **single** grid of 8, 12 and 16 cubical cells on each side. Assign
the two susceptibilities cell by cell. All field interactions across
the interface then use the same volume Green tensor as those inside a
single material. No triangle mesh or junction currents enter this
solution. Compare with 2, 4 and 6 divisions along each outer side in
the [surface solver](../../../antsolve/solvers/joint/composite.py).
Use angular orders 8 and 12. Keep the full complex field and powers
from every resolution.

The first comparison asks whether the difference of the two paths
decreases with joint refinement. Report the last change of **each**
path beside the remaining difference. Investigate any discrepancy
above 2% or any channel where the discrepancy exceeds twice the sum
of both last changes. Agreement is independent numerical evidence
for this geometry. It cannot establish experimental accuracy.


## Results

The first three grid pairs left the two predictions of heat 3.33% apart
for x and 6.01% for y. The volume solution was still changing by 2.12%
and 3.32%, respectively, between 12 and 16. We added the 8-cell surface
and the 24, 32 and 48-cell volume grids. The table reports the
**relative difference from the volume calculation**, in percent.
The last two rows for each polarization give the changes within each
method, relative to its finer result.

| Electric field | Surface / volume cells per side | Extinction | Scattering | Heat | Complex field |
|---|---|---:|---:|---:|---:|
| Normal | 2 / 8 | 2.207 | 1.798 | 49.307 | 4.684 |
| | 4 / 12 | 0.770 | 0.252 | 6.666 | 1.392 |
| | 6 / 16 | 0.538 | 0.289 | 3.333 | 0.745 |
| | 8 / 24 | 0.145 | 0.026 | 1.454 | 0.347 |
| | 8 / 32 | 0.105 | 0.183 | 0.762 | 0.257 |
| | 8 / 48 | 0.300 | 0.349 | 0.237 | 0.244 |
| | Surface change, 6 → 8 | 0.239 | 0.267 | 0.070 | 0.178 |
| | Volume change, 32 → 48 | 0.196 | 0.166 | 0.521 | 0.119 |
| Tangential | 2 / 8 | 11.622 | 7.650 | 63.321 | 5.861 |
| | 4 / 12 | 3.116 | 2.258 | 13.739 | 1.961 |
| | 6 / 16 | 1.738 | 1.385 | 6.013 | 1.106 |
| | 8 / 24 | 0.678 | 0.504 | 2.750 | 0.476 |
| | 8 / 32 | 0.233 | 0.107 | 1.728 | 0.270 |
| | 8 / 48 | 0.108 | 0.200 | 0.970 | 0.197 |
| | Surface change, 6 → 8 | 0.105 | 0.155 | 0.467 | 0.112 |
| | Volume change, 32 → 48 | 0.341 | 0.306 | 0.746 | 0.186 |

At the finest resolutions, the surface and volume methods give **156.76
and 156.39 nW** of heat for the normal field and **270.87 and 268.27 nW**
for the tangential field. All four quantities meet both investigation
thresholds for each polarization. The difference in scattering for x
is smaller against the 24-cell volume than against the 48-cell volume.
Agreement between any single pair of meshes can be fortuitous.
The [raw records](scatter.csv) include the vector fields and both
power integrals. Only the volume calculation computes heat independently
of the exterior fields.

## Where does the apparent absorption of a lossless block go?

Set both imaginary parts to zero. Hold the geometry, illumination and
real parts fixed. For these materials the exact heat is zero. The
physical scattered field carries away all the incident work. A coarse
surface solution instead produces a deficit.

The [control](leakage.py) exposes the interior currents by solving the
full interface equations, before eliminating any variables. Each region
has a pair of equivalent currents. For a finite region those currents
represent the interior field and should cancel outside it. To test
that cancellation, imagine filling all space with the material of that
region and radiating its currents into that medium. For real index $m$
use wavenumber $m k$ and impedance $\eta_0/m$. This is an auxiliary
field, with no external source in that medium.

The real work of the surface matrix is a sum of the outward radiation
integrals of its separate homogeneous regions. The interior equivalent
currents reproduce a nonzero interior field even when the auxiliary
radiation outside is exactly zero. Discrete currents need satisfy the
interface equations only as tested on the mesh. They need not cancel the
entire exterior field. Separate the two contributions to the deficit
using

$$
P_{\rm ext} - P_{\rm scattered}
 = P_{\rm aux,1} + P_{\rm aux,2} + \delta_{\rm integration}.
$$

We measure the first two terms on the right by integrating the
auxiliary radiation patterns independently. For this lossless case,
the remaining difference tests quadrature and roundoff. A smaller
linear solve residual alone cannot eliminate the auxiliary radiation.

| Surface cells per side | Normal, nW | % of extinction | Tangential, nW | % of extinction |
|---:|---:|---:|---:|---:|
| 2 | 50.0556 | 2.9600 | 89.2555 | 2.6940 |
| 4 | 2.0029 | 0.1176 | 13.0759 | 0.4123 |
| 6 | 0.4931 | 0.0288 | 3.1831 | 0.1002 |
| 8 | 0.2303 | 0.0134 | 1.8347 | 0.0577 |

These are the sums of the two [auxiliary powers](leakage.csv). On the
coarsest grid the remaining relative differences of $7.1\times10^{-8}$
and $1.3\times10^{-7}$ missed the $10^{-8}$ accounting check. The other
grids met it. Changing only the smooth matrix rule on the coarsest grid
from 12 nodes to a [9 by 9 Gauss rule](leakage-gauss.csv) reduced the
two differences to $5.8\times10^{-15}$ and $2.3\times10^{-15}$.
The auxiliary powers changed by less than three parts per million.
**The separation of the two errors matters.** More accurate integration
makes the balance close. Refinement is what reduces the spurious
radiation of the interior currents here.

The finest lossless residual for the tangential field is about 1.8 nW.
The two *lossy* calculations differ by 2.6 nW. Loss changes the
currents and the propagation in both volumes. The lossless result
puts the discrepancy in perspective, but does not give a correction
to subtract or a bound on the lossy result.

## Reproduce

The audit uses Python alone. For a new solve use PyTorch, NumPy,
SciPy and the surface solver's C++17 compiler. Run one numerical
thread. The first two commands produce the volume and surface parts
of `scatter.csv`, in that order, with a shared header. The next two
produce the lossless cases and their quadrature control.

```sh
python -m research.validation.split.scatter volume 8 12 16 24 32 48
python -m research.validation.split.scatter surface 2 4 6 8
python -m research.validation.split.leakage 2 4 6 8
python -m research.validation.split.leakage 2 --gauss
python -S -m research.validation.split.scatter_check
python -S -m unittest research.validation.split.test_scatter
```
