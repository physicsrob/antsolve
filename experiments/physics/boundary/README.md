# The field of a solid dielectric from its surface

A tangential PMCHWT solve on 500 triangles reproduced the change in a point
dipole's impedance beside a sphere to **0.11%** and two sensitivities to
**0.26%**. On the 80 mm cube, total power looked right while a field
component 1 mm outside was off by 26%. Refining just four face cells closed
that gap. The corner remains unresolved.

This tests the dielectric block of the [joint equations](../../../research/physics/joint.md)
and the [boundary proposal](../../../research/physics/dielectric-boundaries.md).
It handles one closed homogeneous nonmagnetic body in air and sources
separated from it. Everything here is research code.

## An independent sphere test

Use peak phasors $e^{j\omega t}$, air impedance 376.73 Ω, $k_0=10$ rad/m
and a sphere of radius 0.1 m at the origin. Place a 1 A·m electric current
moment at $z=d=0.2$ m, directed along $z$ or $x$. Measure
$\Delta Z=-\hat u\cdot E_\mathrm{scat}$ per unit moment in Ω/m².
The distance derivative moves the source and receiver together.

Worst relative errors against the [independent multipole solution](../mie/evidence.md)
cover both orientations and $\epsilon_r=2$ and $4-0.2j$. The [raw data](dipole.csv)
include the lossless air control. All runs retain the interface at unity contrast.

| Triangles | Unknowns | $\Delta Z$ | $\partial_d\Delta Z$ | $\partial_{\epsilon_r}\Delta Z$ |
| ---: | ---: | ---: | ---: | ---: |
| 80 | 240 | 2.47% | 9.88% | 2.28% |
| 180 | 540 | 0.386% | 0.738% | 0.684% |
| 320 | 960 | 0.192% | 0.413% | 0.301% |
| 500 | 1500 | 0.107% | 0.256% | 0.163% |

At 500 triangles the largest air residual is 0.288 Ω/m². The nonzero
material derivative at unity agrees to 0.14%. With loss, the radial case
radiates 1248.84 W and absorbs 15.911 W, versus 1248.93 W and 15.930 W
from multipoles. Radiation integrates the coherent sum of incident and
scattered far fields. Absorption here is the remaining source power.

**Geometry matters.** Every row above rescales the inscribed polyhedron
to the analytical sphere volume before solving. Leaving its vertices
on the sphere loses 2.19% of the volume at 500 triangles. In the
[plane wave test](sphere.csv) at $\epsilon_r=2$ this changes the scattering
efficiency error from 0.021% to 4.01%. The independent
[Mie series](https://doi.org/10.1364/AO.19.001505) gives 0.14816178.
At both nonzero contrasts the volume-matched complex forward and backward
amplitudes agree to 0.013%.

## Where the cube needs more resolution

Center the [80 mm cube](../../../research/physics/first-experiment.md) at the
origin for the isolated check. Use $k_0=6.28302724334492$ rad/m and illuminate
along $+z$ with $E_x=1$ V/m. Each face has $n^2$ squares split on alternating
diagonals. For $\epsilon_r=2-0.2j$ the [boundary calculation](cube.csv)
and the [volume solver](../volume/data/cube.csv) give the following powers.

| Method | Scattered (nW) | Extinction minus scattering (nW) | Inward flux (nW) | Volume loss (nW) |
| --- | ---: | ---: | ---: | ---: |
| Boundary, $n=4$ | 17.110 | 518.025 | 518.025 | 518.053 |
| Boundary, $n=6$ | 17.124 | 518.657 | 518.657 | 518.530 |
| Boundary, $n=8$ | 17.129 | 518.905 | 518.905 | 518.982 |
| Volume, $32^3$ | 17.134 | | | 519.126 |

The flux uses total fields on a separate sphere of radius 0.16 m.
Volume loss integrates $-k_0\operatorname{Im}(\epsilon_r)|E|^2/(2\eta_0)$
from the interior fields at $10^3$ Gauss nodes. At $n=8$ using $8^3$
nodes gives 518.946 nW. Radiating the volume polarization current also
recovers the surface forward amplitude within 0.014%. At $n=8$ a lossless
cube with $\epsilon_r=2$ scatters 16.535 nW with 0.41 fW apparent absorption.
An air cube scatters 0.012 fW.

At $(41,0,0)$ mm the [scattered field](proximity.csv) on the uniform
$n=8$ mesh differs from the [volume result](../volume/data/proximity.csv)
by 2.88% in $E_x$ and 25.96% in $E_z$. Add five nested square rings to
the four center cells on the nearest face. The minimum pitch falls from
10 to 0.3125 mm, and 80 extra triangles bring these differences down to
0.144% and 0.026%. These numbers measure agreement between discretizations.
The volume calculation itself still moves under refinement.

At $(41,39,39)$ mm [local refinement on three faces](corner.csv) and
[volume refinement](../volume/data/corner.csv) leave a **1.50%** difference
in the electric field vector norm, even at 0.208 mm minimum boundary pitch
and $48^3$ volume cells. The latter still has 1.67 mm cells. Increasing
the corner quadrature order from 10 to 14 at fixed mesh also changes the
field. Compare edge-adapted bases and independent volume refinement here
before trusting very close coupling.

## How the solver connects to metal

The [implementation](body.py) uses [RWG](https://doi.org/10.1109/TAP.1982.1142818)
unit edge fluxes on a watertight outward-oriented mesh. With outward normal
$\hat n$ the unknowns are $q=[J,M/\eta_0]$ where $J=\hat n\times H$ and
$M=-\hat n\times E$. Test the incident $E,\eta_0 H$ against the two sets
of RWGs to obtain $b$. With $G_i=e^{-jk_i R}/(4\pi R)$ and
$k_i=k_0\sqrt{e_i}$ define $V_i$ as the weak vector single layer,
$S_i$ as the scalar single layer on both surface divergences, and $K_i$
as the weak principal value curl. Summing both sides cancels the jumps.

$$
Dq=b,\qquad
D=\eta_0\sum_{i=0}^1
\begin{bmatrix}
jk_0(V_i-S_i/k_i^2)& K_i\\
-K_i&jk_0(e_i V_i-S_i/k_0^2)
\end{bmatrix},
\qquad (e_0,e_1)=(1,\epsilon_r).
$$

For exterior electric sources in columns of $b$, add the unconjugated
reaction $-b_E^T q_J+b_H^T q_{M/\eta_0}$ to the metal matrix before solving
for its currents. A rigid translation preserves $D$. Material differentiation
uses $q'=-D^{-1}D'q$ with the same factorization. The fixed-mesh derivative
includes the interior wavenumber, the divergence terms and the curl.

The [kernel](kernel.cpp) extends the [triangle experiment](../../bends/triangles.md).
For close pairs it removes the $1/R,R,R^3$ terms from the Green function
and evaluates their source moments and gradients using
[edge integrals](https://doi.org/10.1109/TAP.1984.1143304) and solid angle.
In the curl, $\nabla_x G\times(y-a)=\nabla_x G\times(x-a)$.
The same gradients recover fields close to the interface by potentials.
Direct dyad sampling can miss the nearly singular integral by orders of
magnitude. Use it as a distant cross-check only.

Usually the solver computes one triangle-pair order and fills the reciprocal
entry. With both orders integrated independently the
[signed transpose defect](conditioning.csv) drops from $9.6\times10^{-6}$
to $5.4\times10^{-7}$ as outer quadrature order rises from 10 to 14 on
the four-ring $n=4$ mesh. The estimated 1-norm condition number grows from
3,870 to 616,000 upon adding those rings. Solving to a residual near
$10^{-14}$ alone says little about field accuracy. Study
[conditioning](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2004RS003169)
and close-panel quadrature before scaling up. Dense costs, resonant high
contrast, contact and embedded sources remain outside this demonstration.

## Reproduce

Run from the repository root with NumPy, SciPy and a C++17 compiler.
The shared object builds in a temporary directory. Select one study with
`--case sphere`, `cube`, `corner` or `conditioning`. The CSVs record SI units,
complex values in real and imaginary columns, and absolute errors unless
indicated otherwise.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.boundary.test_boundary
python -m experiments.physics.boundary.study --output experiments/physics/boundary
```

```python
from experiments.physics.boundary import cube
from experiments.physics.boundary.reference import plane

body = cube([0, 0, 0], 0.08, 4, 6.28302724334492)
rhs = body.test(*plane(body.k, body.points))
q = body.solve(2 - 0.2j, rhs)
e, h = body.potentials(q, [[0.074, 0, 0]])
far = body.far(q, [[0, 0, 1], [0, 0, -1]])
```

Fields supplied to `test` have shape `(points, 3)` or `(points, 3, drives)`.
`potentials` returns scattered fields externally and total fields with
`interior=epsilon_r` inside. Keep evaluation points off the interface.
`far` returns Cartesian $r e^{jk_0r}E_\mathrm{scat}$ in volts for one solution.
