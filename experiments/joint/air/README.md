# Can the solver see the reflector through an air-filled cube?

The reflector changes both the driven current and the field reaching the
cube. Remove just the direct interaction between the reflector and cube
and the predicted changes in the two slopes miss by **96.67% and 62.80%**.
With all interactions present the errors are **0.088% and 0.274%**.

We used the [original geometry and 1 V feed](../../../research/physics/first-experiment.md).
The nominally transparent 80 mm cube stays in the solve at $\epsilon_r=1$.
For input impedance $Z$, define the material slope
$S=\partial Z/\partial\epsilon_r$ and its change per metre toward the
wire $T_x=\partial S/\partial x_c$.
The [independent reference](../../physics/plate/README.md) uses just the
two metal solutions in air. For electric field $e$ per feed ampere, it
integrates $e\cdot e$ throughout the cube for $S$ and on opposite faces
for $T_x$, with no conjugation.

| Quantity | Tube alone | With reflector | Difference | Reference difference |
| --- | ---: | ---: | ---: | ---: |
| $S$ (Ω) | 0.65078 + j2.65756 | 1.18399 + j4.90174 | 0.53321 + j2.24418 | 0.53264 + j2.24612 |
| $T_x$ (Ω/m) | 14.847 + j109.199 | 12.258 + j122.329 | −2.589 + j13.130 | −2.622 + j13.145 |

Both differences pass the [original criteria](../../../research/physics/first-experiment.md#how-to-disprove-a-candidate).
The material slope has little margin on the spread test.

| Reflector contribution | Absolute error | Relative error / limit | Combined spread / limit |
| --- | ---: | ---: | ---: |
| $S$ | 0.00202 Ω | 0.0876% / 1% | 0.2908% / 0.3% |
| $T_x$ | 0.03670 Ω/m | 0.2738% / 3% | 0.6452% / 1% |

## How far the comparison reaches

The first trial used **594 unknowns** and missed both targets. The five-sided
tube had 26 axial intervals, the plate had five cells per side and the
cube two, with assembly order 8. The predicted differences were
$0.52981+j2.27006$ Ω and $-2.31791+j12.70072$ Ω/m, off by 1.044% and
4.018%. The live test retains this coarse setup.

The main run kept all **4,316 unknowns** free. The tube had
52 intervals and 12 sides. The plate had 20 cells per side, graded
toward the edges, and the cube had six per side. The individual slope
errors were 0.116% and 0.101% for $S$ without and with the reflector,
and 0.201% and 0.192% for $T_x$.

[Complex observations](measure.csv) include separate changes to 78
intervals, 16 sides, 24 plate cells per side, eight cube cells per side
and assembly order 14 from 12. For distinct surfaces we compared
symmetric triangle rules of degree 5 and 6, using 6 for the main run.
The [shifted solves](moves.csv) check $T_x$ by differencing $S$. For the reflector's
contribution the discrepancy from the analytic slope fell from 0.005153
to 0.001289 to 0.000323 Ω/m for 1, 0.5 and 0.25 mm steps.

The [comparison](comparison.csv) adds magnitudes of the changes, the
[reference spread](../../physics/plate/spread.csv) and, for $T_x$, both
the final halving change and the discrepancy at 0.25 mm. This spread
measures sensitivity to the last refinement steps. A common bias can remain.
The [audit](study.py) also requires the omission control to miss its
target and each reference difference to exceed ten combined spreads.

## How the calculation works

[model.py](model.py) uses the package's metal, dielectric and mutual
operators and their analytic first derivatives. Let $j$ collect all metal
edge currents, $q$ the cube's electric and scaled magnetic edge currents
$(J,M/\eta)$, $H=\operatorname{diag}(I,-I)$ and $G=\operatorname{diag}(I,H)$.
For unit drive $v$ padded with zeros off the tube, set

$$
A=\begin{pmatrix}B&X^T H\\ X&D\end{pmatrix},
\quad y=A^{-1}v,\quad Z=1/(v^T y),\quad u=Zy.
$$

$B$ includes the mutual response of both conductors. $X$ couples them
to the cube. The omission control zeroes the plate columns of both $X$
and $X_x$, removing that interaction in both directions.

Reciprocity makes $GA$ symmetric under ordinary transpose. Subscripts
$\epsilon$ and $x$ denote partial derivatives with respect to relative
permittivity and cube position. $A_\epsilon$ has only the interior term
in $D_\epsilon$, while rigid motion changes only $X$ and its reverse.
Since $A_{\epsilon x}=0$,

$$
S=u^TGA_\epsilon u,\quad Z_x=u^TGA_xu,\quad
u_x=(Z_x/Z)u-A^{-1}A_xu,\quad T_x=2u_x^TGA_\epsilon u.
$$

These are bilinear reactions, with no complex conjugation. We keep the
discretization residual $Z_x$ even though an exactly transparent cube
would give zero. At the central placement it is $0.0498+j0.3386$ Ω/m
without the reflector and $0.0226+j0.3608$ Ω/m with it. Refining just
the cube to eight cells per side reduces the latter to $0.0093+j0.1510$
Ω/m. Use a metal-only solve as the unloaded reference for a physical
block. Appreciable contrast needs a separate check of multiple scattering.

The two solves use block Gauss–Seidel to reuse factorizations while
moving the cube. Each solve must reach a relative Euclidean residual
below $2\times10^{-9}$ in the full system.
[test_air.py](test_air.py) checks the formula for $S$ and $Z_x$ against
PyTorch differentiation through `DefaultSolver().solve_surfaces` on a small
mesh, then compares $T_x$ with shifted solves. This experiment
computes the mixed derivative using just the first derivatives of the
package operators.

## Reproduce the checks

From the repository root the first command reads the retained results
using only the standard library. The live test and full study use NumPy,
SciPy, CPU PyTorch and a C++17 compiler.

```sh
python -m experiments.joint.air.study
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m unittest experiments.joint.air.test_air
python -m experiments.joint.air.study --run .build/joint-air
```
