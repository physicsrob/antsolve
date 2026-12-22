# Does the new metal equation scatter like a conducting disk?

[The disk series](../../physics/disk/reference.py) predicts how a perfectly
conducting disk in air scatters a wave at normal incidence. This [test](disk.py)
uses the full matrix from [Antsolve's surface solver](../../../antsolve/solvers/joint/metal.py).
Every interior edge of the mesh carries a free complex current, with zero
flux across the rim. The calculation uses no azimuthal symmetry.

**At $ka=0.6$ the finest grid meets the [preselected limits](../../../research/physics/conducting-surfaces.md#decision-tests-and-difficulty)
of 1% for normalized scattering and 2% for the radius derivative.**
The coarsest grid misses scattering by 7.7% while balancing radiated
and extracted power within four parts in $10^{15}$.
The [public Gray-Hoverman example](hoverman.md) checks the same
metal equation on a rectangular reflector behind a driven antenna.

| Sides × rings | Independent currents | $Q$ | Error | $dQ/da$ (1/m) | Error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 24 × 5 | 228 | 0.0785932 | −7.71% | 0.602205 | −7.93% |
| 48 × 9 | 792 | 0.0830874 | −2.44% | 0.637685 | −2.50% |
| 80 × 15 | 2,240 | 0.0843974 | −0.90% | 0.647988 | −0.93% |
| Series | | 0.0851627 | | 0.654057 | |

## What the test measures

Use a disk in the xy plane, radius $a=0.6$ m and $k=1$ rad/m. A 1 V/m
peak incident wave polarized along x arrives from +z. With this illumination
the phase is constant across the disk. Testing that field against the
metal current shapes exercises the same voltage functional as driving a
wire. For each triangle and its vertex $v$, the unit outgoing edge flux
$J=(r-v)/(2A)$ gives the following exact field test for a constant $E$.

$$
\int_T J\cdot E\,dS = (r_{\rm centroid}-v)\cdot E /2.
$$

The experiment samples the outgoing radiation of these currents without
calling the solver's field routines. A 4 × 4 Gauss rule integrates each
triangle, then 8 polar and 16 azimuthal points integrate the squared
transverse field over the full sphere. Divide this power by incident
intensity times $\pi a^2$ to get the dimensionless coefficient $Q$.
The second power estimate comes from work by the incident field.

Each row uses two solves at $a\pm h$ with $h/a=10^{-4}$. The average
estimates $Q(a)$ and the centered difference estimates $dQ/da$. Recompute
the incident normalization at each perturbed radius. Compare both with
[Anthonissen and Boersma, Eq. 4.85](https://pure.tue.nl/ws/files/2315879/447139.pdf#page=56)
using the [previously checked coefficients](../../physics/disk/README.md).
The physical area always uses the target radius.

The vertices lie on concentric rings with radii proportional to
$\sin(i\pi/(2m))$ for $m$ rings, including the inscribed outer polygon.
The number of points on each ring scales with circumference, rounded
to a multiple of four. Adjacent rings alternate between zero and a
half-step angular offset. Delaunay triangles of the unit disk stay fixed
for the two perturbations. Refinement changes both the polygon and the
current space. The slope uses finite differences and does not establish
automatic differentiation of arbitrary vertex motion.

## Reproduce

Run from a source checkout with NumPy, SciPy, PyTorch and a C++17
compiler. SciPy is used here to triangulate the disk and access the
earlier series reference. The installed solver needs no SciPy.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_metal
python -m experiments.joint.metal.disk --read
python -m experiments.joint.metal.disk --grid 0
python -m experiments.joint.metal.disk --write .build/disk.csv
~~~

The second command checks the [recorded values](disk.csv) without running
a solve. The third runs the smallest mesh and the last runs all three.
The table used the integration kernel at `6b49ae5`. On the smallest mesh,
repeating the calculation at `18fc2a1` changed both $Q$ and its slope
by less than $2\times10^{-13}$ relative.

## Specify a tilted sheet

A square made by `metal.sheet` faces +x. A mesh supplied directly to the
solver can have any fixed orientation and grading. For example, rotate
the square about z, preserving the numbered edges, then translate it.

~~~python
import numpy as np
from antsolve.solvers.joint import mesh, metal

square = metal.sheet((0, 0, 0), side=0.5, cells=12)
a = np.deg2rad(20)
c, s = np.cos(a), np.sin(a)
turn = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
vertices = square.points @ turn.T + [-0.15, 0, 0]
tilted = mesh.surface(vertices, square.triangles)
~~~

This constructor fixes the geometry. Supply a live translation at solve
time for a position derivative. The [metal tests](../../../tests/joint/test_metal.py)
also rotate a nonplanar sheet and reverse the winding of all triangles.
Winding reversal reverses the basis signs while leaving physical currents
and port work unchanged.
