# Does the port measure the same current on a finer tube?

**Yes.** The driven span keeps its physical length through both axial
and circumferential refinements. An independent test imposes an axial
current of $0.3-j0.4$ A on the driven part of the tube and adds a
circulating current of $j11$ A/m. Testing the edge fluxes with the
drive vector recovers the axial current to eleven decimal places.

## What the drive represents

The [geometry](../../../antsolve/solvers/joint/tube.py) places rings at
the endpoints of a straight open tube and both boundaries of its
central driven span. On the driven faces let $E_d=\hat t/\ell$, with
$\ell$ the driven length and $\hat t$ the unit vector toward the end.
The line integral along that span is 1 V peak. For surface current $J$,
the corresponding measurement is

$$
\int_S E_d\cdot J\,dS =
\frac{1}{\ell}\int_{-\ell/2}^{\ell/2}
  \left(\oint_{\text{polygon}}\hat t\cdot J\,dl\right) ds.
$$

The [tests](../../../tests/joint/test_tube.py) generate edge fluxes
directly from the known densities on each face. For a nonuniform
current, assign arbitrary complex edge fluxes and use the surface
divergence theorem. At a fraction $t$ across an axial band, the cut
encloses fractions $2t-t^2$ and $t^2$ of the two triangles in each
sector. Since the divergence is constant on each triangle, adding
two thirds and one third of their respective net outward fluxes to
the incoming current gives the band mean. Averaging the driven bands
checks the port independently for nonuniform currents. The tests also
cover both polarities of the drive, the open rims and the unit line integral.
The physical feed is an impressed field on continuous metal. The
[physical gap study](../../physics/feed/README.md) addresses other
ways of driving the wire.

## A tilted dipole without the reflector

Use the [oblique fixture](../../physics/offset/protocol.md) in air,
with the plate removed. The dipole is 500 mm long with vertices 1 mm
from its axis and a $500/21$ mm driven span. Each row solves the full
electric surface equation at 299.792458 MHz with all shared edges
free to carry current. The independently calculated
[1,024-mode circular cylinder](../../physics/cube/README.md) gives
$85.01334+j49.35753$ Ω. The final column shows the magnitude of the
complex impedance difference divided by the cylinder magnitude.

| Axial intervals | Polygon sides | Edge currents | Impedance (Ω) | Difference |
| ---: | ---: | ---: | ---: | ---: |
| 26 | 8 | 616 | 84.60175 + j48.53961 | 0.931% |
| 26 | 12 | 924 | 84.71495 + j48.61034 | 0.818% |
| 52 | 8 | 1240 | 84.75032 + j49.02617 | 0.430% |
| 52 | 12 | 1860 | 84.85583 + j49.07725 | 0.327% |

Doubling axial resolution had more effect here than increasing the
polygon from eight sides to twelve. The latter also changes the metal
shape. Orientation and implementation give a separate check on the
same polygons. All four [solves](isolated.csv) agree to within 14 µΩ
with the [earlier vertical meshes](../../bends/evidence/rwg_straight.csv).
That comparison shares the triangle integration method, with a different
quadrature degree. These data concern isolated metal only.

Run the quick tests first. The [study](study.py) needs a C++17 compiler,
NumPy and CPU PyTorch and reads the two reference tables from this checkout.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_tube
python -m experiments.joint.tube.study
~~~
