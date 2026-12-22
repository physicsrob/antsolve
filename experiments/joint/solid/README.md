# Can a faceted dielectric reproduce the response of a sphere?

**The sphere's volume matters even at 320 triangles.** With every vertex
on the sphere at $\epsilon_r=2$, the radial dipole reaction on the $z$
axis missed the analytical answer by 4.06%. Scaling the same polyhedron
to enclose the correct volume cut the discrepancy to 0.067%. In the
same two calculations, the forward scattering error fell from 3.58%
to 0.013%. Equal volume moves the vertices slightly outside the sphere,
so check the clearance again if another object is nearby.

The [study](study.py) exercises Antsolve's installed
[transmission operator](../../../antsolve/solvers/joint/solid.py) without any
conductors. This isolates the dielectric's own equation and its derivative.
The reference expands the exact sphere in
[spherical waves](../../physics/mie/formulation.md). No triangle integrals
enter that expansion.

## What we tested

A sphere of radius 0.1 m sits in air at $k=10$ rad/m. Peak phasors vary
as $e^{j\omega t}$. The materials have relative permittivity 2 and
$4-0.2j$. A third solve keeps the surface in air at $\epsilon_r=1$.

* A plane wave travels along $+z$ with an $x$ component of 1 V/m.
  Compare the forward and back complex amplitudes $r e^{jkr} E_x$ in
  volts. For the material slope, difference the Mie calculation at
  steps $10^{-4}$ and $10^{-5}$ and require agreement to
  $3\times10^{-11}$ V.
* Place radial and tangential unit electric current moments at
  $0.2\,\hat z$ m. Repeat at radius 0.2 m along $(2,-1,2)/3$.
  The two tangential directions are $+x$ and $(1,2,0)/\sqrt{5}$.
  Compare the four dipole self reactions and four transfers between
  positions, normalized per pair of moments in Ω/m². For each self
  reaction move the source and receiver together along that radius,
  giving a slope in Ω/m³. The reference differentiates the
  [Mie series](../../physics/mie/sphere.py) analytically.

For tested incident fields $b=(E,\eta H)$ solve $A u=b$ for
$u=(J,M/\eta)$. The material slope solves $A u'=-A' u$ with $A'$
from the interior medium. For source $j$ and receiver $i$, evaluate
$b_i^T R u_j$, with $R=\operatorname{diag}(-I,+I)$. Reciprocity gives
the distance slope $2 (\partial_d b_i)^T R u_i$. These use an ordinary
transpose. Sample the [input fields](../../physics/boundary/reference.py)
independently using a six-by-six Gauss rule per triangle.

## Where resolution matters

The table gives the largest relative errors against each nonzero complex
Mie prediction at equal volume. Each surface has three times as many
unknowns as triangles. Material derivatives include the transparent case.

| Quantity | 80 triangles | 180 triangles | 320 triangles |
| --- | ---: | ---: | ---: |
| Self reaction | 2.476% | 0.386% | 0.192% |
| Self reaction, permittivity slope | 2.303% | 0.684% | 0.302% |
| Self reaction, distance slope | 9.845% | 0.736% | 0.413% |
| Transfer between positions | 0.533% | 0.125% | 0.054% |
| Transfer, permittivity slope | 0.918% | 0.236% | 0.101% |
| Plane-wave scattering amplitude | 0.185% | 0.058% | 0.025% |
| Plane-wave amplitude, permittivity slope | 0.449% | 0.143% | 0.061% |

On the coarsest mesh the scattering amplitude already looks accurate.
The larger error in motion of a nearby source would matter to an optimizer.

For an interface in air the scattered field and its distance slope
should vanish. At 320 triangles the largest residual self reaction is
0.613 Ω/m² and the largest residual distance slope is 30.32 Ω/m³.
The plane-wave residual reaches 4.35 µV. One cross reaction also vanishes
by symmetry for all materials. We keep all such rows and report absolute
errors when the analytical magnitude falls below $10^{-8}$ in SI units.

## Reproduce

The [CSV](sphere.csv) pairs each complex value, its material slope and
its distance slope where defined with their Mie references. The `match`
column selects equal volume (1) or inscribed vertices (0). The loss
column is $-\operatorname{Im} \epsilon_r$. Transfers use indices 0 and 1
at the first position and 2 and 3 at the tilted position, with radial
before tangential at each point.

Run from a source checkout with NumPy, PyTorch and a C++17 compiler.
The standalone research comparison also uses SciPy. The last command
recomputes the comparisons from the saved table with only the Python
standard library.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_solid
python -m experiments.joint.solid.study --write
python -m experiments.joint.solid.compare
~~~

The measurements apply to an isolated, smooth, homogeneous, nonmagnetic
body with separated sources. The [cube studies](../../physics/boundary/README.md)
cover additional edge and corner errors.
