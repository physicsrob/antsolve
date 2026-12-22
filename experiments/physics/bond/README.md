# Does a shared metal rim fix the box?

**The energy and reciprocity checks improve, but the measured susceptance
remains unexplained.** With the 7.5 mm base drive, the [finest centered
mesh](center.csv) gives **42.59 + j11.45 mS** at 1,140 MHz. Radiation and
accepted power agree to within $4\times10^{-11}$ relative for each drive.
[Antsolve](../attachment/box.csv) gives 44.87 + j11.27 mS and 3.03% excess
power at the base. This research calculation leaves the shipped solvers
unchanged.

The [digitized point](../../../compatibility/validation/evidence/box.csv)
is about 44.5 + j0 mS. [Burke, §3.1, Fig. 3.1.3](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
read the [original measurements](https://doi.org/10.1109/TAP.1987.1144172)
from plots. We sampled his curve ([edition and provenance](../../../compatibility/validation/README.md)).
Neither readout has a known uncertainty. Burke reports a 780 mm square
ground plane in the experiment. This calculation uses his infinite-plane
idealization and does not reconstruct the measured feed.

## What still moves with mesh refinement?

The entries are base susceptance in mS. Each row varies the indicated
resolution around the same middle mesh. A box division count sets both the
horizontal wall mesh and the outer square roof grid. The roof transitions to
geometrically spaced rings near the bond.

| Resolution varied | Coarser | Middle | Finer |
| --- | ---: | ---: | ---: |
| Axial intervals, 16 / 32 / 64 | 12.599 | 11.868 | 11.519 |
| Polygon sides, 8 / 16 / 24 | 12.349 | 11.868 | 11.694 |
| Box divisions per side, 4 / 8 / 12 | 11.718 | 11.868 | 11.941 |
| Vertical wall divisions alone, 4 / 8 / 12 | 11.895 | 11.868 | 11.854 |
| Roof rings, 3 / 6 / 9 | 11.773 | 11.868 | 11.887 |

The magnitude of the change in complex base admittance falls from 0.785
to 0.372 mS on the last two axial refinements. Flipping the diagonals
changes it by 0.059 mS. Raising the singular quadrature order from 10 to
14 and the smooth triangle rule from degree 5 to 6 changes it by less
than 0.000010 mS. These are finite mesh differences. They give no
certified error bound.

Combining 24 sides, 64 axial intervals, 12 × 12 walls and six roof rings
gives 28.05 + j7.00 mS at the raised port. Under that 1 V drive, the
current entering the tube through the passive rim is 34.75 + j7.57 mA.
For all three ports together the minimum conductance is **+82.03 pS**,
compared with [−14.02 µS](../attachment/README.md) for Antsolve. The
weakest mixture with $\|u\|_2=1$ V accepts 41.01383 pW and radiates 41.01379 pW. At
this level, forming the combined current before integrating is important.
The estimated worst relative defect from the two power matrices is about
1 ppm. With a conductance condition number near $10^9$, even that estimate
differs slightly from direct integration of the weakest mixture.

## Exchange with a separate dipole

We use [the earlier receiver](../attachment/exchange.csv), a vertical 60 mm
dipole of radius 0.8 mm, 75 mm off axis. It starts 15 mm above roof height
and has a 7.5 mm centered drive. The raised rod drive begins 22.5 mm
above the rod's lower end. The [ordered-pair runs](exchange.csv) use
eight-sided tubes, 16 axial intervals, 4 × 4 walls and three roof rings.

| Configuration | Raised transfer, Ω | Relative exchange error, raised | Relative exchange error, base |
| --- | ---: | ---: | ---: |
| Antsolve, bonded | 9.972 − j7.532 | 1.34% | 4.33% |
| Bonded, order 8 | 9.87867 − j7.45641 | $2.54\times10^{-8}$ | $2.56\times10^{-8}$ |
| Bonded, order 12 | 9.87868 − j7.45641 | $8.04\times10^{-10}$ | $8.09\times10^{-10}$ |
| Lifted 10 mm, order 12 | 6.92812 − j5.70074 | $3.23\times10^{-9}$ | $4.60\times10^{-9}$ |

The transfer column shows the rod voltage per dipole ampere with zero
current at the rod port. Lifting the tube also fills the roof hole.
For that control [Antsolve's raised mismatch](../attachment/exchange.csv)
is 0.927%. Both models use the same port positions and different meshes.
A finer symmetric solve gives 9.903 − j7.469 Ω for the raised, bonded
case. That shift of 0.027 Ω is far larger than either directional
integration error.

## How current crosses the rim

This follows the [wire–surface design note](../../../research/physics/wire-surface-junctions.md)
and the [earlier attachment controls](../attachment/). At 1,140 MHz a 60 mm
rod stands at the center of a 100 mm conducting cube on an infinite PEC plane.
The open-ended, zero-thickness tube has polygonal cross section with circumradius
0.8 mm. Its lower rim and the edge of a matching hole in the roof share every
vertex and every edge. There is no roof material inside the footprint.

[The model](model.py) uses one [Galerkin electric equation](../../../research/physics/conducting-surfaces.md)
on every triangle. Each [Rao–Wilton–Glisson function](https://doi.org/10.1109/TAP.1982.1142818)
carries signed amperes across an interior edge. The two adjacent triangles have
opposite integrated divergences, even at the right-angle bond. Roof currents can
crowd around the rim without requiring a prescribed radial profile.

We hold the [fixture's drive width](../../solvers/validation/cube.py) fixed.
Each 1 V peak source impresses a uniform axial field on a 7.5 mm band of
continuous metal beginning 0, 22.5 or 37.5 mm above the bottom of the tube.
Its current is the mean axial current through that band. Both raised drives
leave the bond passive. We use $e^{j\omega t}$, 299.8 Mm/s and 376.73 Ω.

The [image calculation](images.cpp) tests one eighth of the centered antenna,
or one half with a receiver. Each test sees all physical sectors and the image
below the plane, with horizontal currents reversed and vertical current preserved.
The wall continues through the plane into its image. No normal current crosses
the vertical symmetry planes. With $N$ physical sectors, one-sector source
matrix $V$ and solved currents $X$ for each drive, $Y=N V^T X$.

## Reading the tests

* [Passivity and radiation](center.csv) use $G=(Y+Y^\dagger)/2$. A peak
  voltage vector $u$ accepts $u^\dagger G u/2$. A separate tensor Gauss
  rule integrates the vector currents with outgoing far-field phase, projects
  both transverse polarizations and integrates the upper hemisphere. It gives
  a radiation matrix $R$ in the same convention. We test single drives, the
  weakest eigenvector of $G$ and the largest deviation from unity among the
  generalized eigenvalues of $(R,G)$. The latter includes all complex mixtures
  and is sensitive to cancellation. The radiation control raises the polar
  and azimuthal counts from 12 × 32 to 16 × 48 and the triangle rule from
  4 × 4 to 6 × 6.
* [Reciprocity](exchange.csv) needs a separate check. The default
  [triangle integrals](../../bends/rwg.cpp) average close pairs for similar
  sizes, and the default assembly fills a transpose. Rows marked
  `directional=1` integrate every ordered pair. Close pairs use singular
  subtraction on the source only. These runs solve a general complex
  system. We invert the selected 2 × 2 block of $Y$ with other impressed
  voltages zero. Exchange error is $2|Z_{12}-Z_{21}|/(|Z_{12}|+|Z_{21}|)$.
* [Focused checks](test_model.py) compare separate one-eighth and one-half
  solves, integrate currents through horizontal cuts in all four drive
  regions and compare arbitrary-current radiation with matrix work before
  solving. One of those currents is supported only on edges of the bond.

## Local real power

[The contour calculation](local.py) cuts across the tube 7.5 mm above the
roof and across a concentric polygon on the roof. Only the raised drive is
active. Write $S$ for the enclosed metal and
$\Phi(x)=\int (\nabla_s\cdot J)(y)e^{-jk|x-y|}/(4\pi|x-y|)\,dS_y$
for the scalar integral over all currents and images. The net outward real
power follows from $-\Re\int_S J^*\cdot E\,dS/2$. Integrating by parts on
$S$ adds

$$
\frac12\Re\left[\frac{j\eta}{k}
  \oint_{\partial S}(J^*\cdot\nu)\Phi\,dl\right]
$$

to the restricted matrix work, where $\nu$ points outward along the surface.
Only basis functions crossing the contour need reintegration. Each function
wholly inside has zero tested voltage. This estimates the local flux from
electric work on the metal. It shares triangle moments with the solve.

For the [local controls](local.csv), the polygon has eight sides and
circumradius 3.572 mm. On 6 × 6 walls the residual falls from **5.235
to 2.754 to 1.228 µW** as axial intervals and roof rings increase together
from 16 and 4 to 64 and 16. The last residual is 88 ppm of accepted power.
The restricted work alone gives +2,920.365 µW. The boundary term contributes
−2,919.137 µW. Raising the line rule from 12 to 20 points changes the residual
by less than $4\times10^{-10}$ of accepted power. Global balance can look
excellent while local work still depends on mesh size.

## What remains open

This is one centered fixture and one frequency. It changes the tube, box
and coupling together, so the improvement cannot be attributed to the bond
alone. The experiment supplies a resolved surface reference for a future
thin-wire continuation. Next compare that continuation with these raised
drives while varying its radius of support. Check radius derivatives and
corner placement separately. The base measurement still needs a physical
feed model, reference plane and finite ground study.

## Reproduce

From the checkout root with NumPy, SciPy and a C++17 compiler, run the
focused checks and regenerate the three small tables in a scratch directory.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.bond.test_model
python -m experiments.physics.bond.study .build/bond
python -m experiments.physics.bond.local .build/bond
~~~
