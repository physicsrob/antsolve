# Integrating the metal on a bend

For a fixed current basis on a round conductor, how well does the integral
equation handle two patches that coincide or share a rim? At order 12 the
largest scaled matrix difference from independently integrated Cartesian
moments was **4.54 × 10⁻¹²** on three two-panel turns. A separate check of
nine harmonics on a cylinder gave **4.22 × 10⁻¹¹**. These are observed
quadrature differences. They leave mesh convergence, the adequacy of the
current space and agreement with physical measurements as separate questions.

## What was integrated

[The surface equation](../../bends/methods.md#surface-equation) uses
exp(+jωt), the outgoing Green function exp(−jkR)/(4πR), and the surface
divergence divided by k. The assembled impedance in ohms is

$$
Z = j \eta k \left(V^T G_v V - D^T G_s D\right).
$$

The [sparse lifts](../../../antsolve/solvers/joint/round.py) map global
coefficients to vector moments V and charge moments D on each panel.
[Assembly](../../../antsolve/solvers/joint/_curved.cpp) holds one local
block at a time, projects it immediately and adds its transpose by
reciprocity. The final dense matrix remains quadratic in the number
of unknowns. This avoids keeping another quadratic table of unprojected
moments on a long graded wire.

* Along straight sections, parallel legs or one circular arc, separation
  fixes the kernel. Average the polynomial overlap exactly, including the
  product of two quadratic axial corrections. Use a sixth-power substitution
  at the logarithmic endpoint. Consecutive straight spans use arclength,
  including across a feed boundary.
* At a common rim between sections, measure both local distances outward
  from the join. Split their square into two triangles and use a cubic radial
  substitution. This keeps the coordinate origin at the singular point.
* For nearby points on a smooth path, resolve the angular ridge with
  δ = (d/a) sinh u, where a is wire radius and d is a separation scale.
  Tight turns need a smaller d, as shown below. A distant portion of the
  same path can pass close to the wire with unrelated azimuths. It uses
  the [disjoint ring transform](../../../antsolve/solvers/joint/_separated.hpp)
  shared with coupling between conductors.

## Independent numerical controls

Take a = 1 mm and k = 350 rad/m. The three curved fixtures use angular
order 2, a 2 mm turn radius and an oblique initial azimuth along (3,4,0).
The [Cartesian rule](../../bends/test_pairs.py) integrates physical current
vectors and divergence in three dimensions. For coincidence it splits the
axial and angular separations into triangles. For a common rim it divides
the two endpoint distances and the azimuthal separation into three pyramids.
The reference uses the same trial functions, dense projection and orders
10 and 16 with twice as many mean azimuths. The cylinder control integrates
each cosine charge and its hoop current over a 2 mm straight panel with
a separate two-triangle rule at orders 32 and 48.

| Control | Reference step | Order 8 | Order 12 | Order 16 |
| --- | ---: | ---: | ---: | ---: |
| Quarter turn split into two panels | 8.42e−8 | 7.59e−11 | 4.54e−12 | 5.44e−12 |
| 2 mm straight meeting a quarter turn | 3.70e−10 | 4.06e−10 | 3.45e−12 | 2.28e−13 |
| Two turns in perpendicular planes | 6.69e−10 | 2.11e−9 | 3.20e−12 | 1.84e−13 |
| Nine cosine charge harmonics | 5.49e−14 | 5.92e−8 | 4.22e−11 | 3.24e−13 |

For each row i of the finer reference matrix take sᵢ = maxⱼ |Zᵢⱼ|.
The table reports maxᵢⱼ |ΔZᵢⱼ| / √(sᵢsⱼ). The first column compares both
reference orders. The other columns use the finer reference. The split
quarter turn reaches a plateau near 5 × 10⁻¹². The [raw table](controls.csv)
also records the maximum matrix magnitude, last diagonal entry and symmetry
check. Symmetry is imposed during assembly.

[Focused tests](../../../tests/joint/test_singular.py) exercise individual
physical entries, a vanishing bend angle and the axial limit on a 14.04 m
graded tube. Splitting a straight and an arc into halves preserves the
coarse matrix when the same currents are used as trials and tests. A
separate four-coordinate quadrature checks two reversed 0.4 mm legs with
a 0.2 mm surface gap. The legs belong to one continuous hairpin. That
check exercises the sign of the axial and azimuthal currents and complements
the independently driven 40 mm pair.

## The inner rim

On a circular turn of centerline radius b the inner edge contracts by
h = 1 − a/b. Using centerline distance alone for d missed a narrow peak
as h approached zero. The kernel now reduces d by a factor min(1, 2h) and
increases sampling in the mean angle. The [original probe](before.csv)
at commit `4533f8e` and the [revised calculation](radius.csv) use a single
quarter-turn panel and compare each quadrature with its own order-20 result.

| b/a | Original order 12 | Revised order 12 | Rotating the frame at order 12 |
| ---: | ---: | ---: | ---: |
| 1.5 | 8.18e−13 | 8.28e−13 | 3.02e−15 |
| 1.1 | 1.73e−8 | 1.12e−12 | 6.72e−14 |
| 1.05 | 1.38e−6 | 1.17e−12 | 1.95e−14 |
| 1.01 | 3.18e−4 | 1.22e−12 | 1.34e−14 |
| 1.005 | 1.52e−3 | 1.22e−12 | 4.31e−14 |

The rotation test changes the initial transverse axis from x to (3,4,0)
and rotates each sine/cosine pair by its harmonic number times the frame
angle. Neither refinement nor rotation is an independent physical reference.
The angular grid has a finite limit of 384 points. For example b/a = 1.001
at order 12 exceeds it and raises `ArithmeticError`. The scope is one open,
tangent-continuous, nonintersecting tube with fixed radius. A conductive
joint or contact between different bodies needs its own formulation.

## Replay

The first command checks the archived tables using only the standard
library. The focused tests and radius sweep require the package environment
and a C++17 compiler. Add SciPy for the Cartesian study.

~~~sh
python -m experiments.assembly.singular.check
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest tests.joint.test_singular
out=$(mktemp -d)
python -m experiments.assembly.singular.study "$out/controls.csv"
python -m experiments.assembly.singular.radius "$out/radius.csv"
python -m experiments.assembly.singular.check "$out"
~~~
