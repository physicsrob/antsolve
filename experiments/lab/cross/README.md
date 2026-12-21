# Independent check of a coated two-wire line

**All 48 comparisons passed.** The [angular solver](../transverse/) and an
open-boundary finite-element calculation agree even with just 20 µm of air
between two dissimilar jackets. That case gives $51.9074-j0.51979$ pF/m.
At 2 V peak differential drive, the jackets dissipate 16.1433 and 49.1756
µW/m. The spacing derivative of capacitance was the most sensitive result.

We fixed the [six cross sections, constants and criteria](protocol.md)
in `b375ffb`. Both teams committed predictions before exchange. The
[finite-element reference](results.csv) is from `4a5690a` and the
[angular calculation](../transverse/results.csv) is from `39cf026`.
The table gives the largest **relative** differences over nonzero values,
using the fine finite-element value in each denominator. Every expected
zero matched exactly.

| Quantity | [Medium to fine](refinement.csv) | Angular to fine | Allowed between methods |
|---|---:|---:|---:|
| Complex capacitance | 5.52e−8 | 9.17e−11 | 1e−4 |
| Conductance | 3.60e−7 | 7.57e−10 | 1e−3 |
| Characteristic impedance | 2.76e−8 | 4.58e−11 | 1e−4 |
| Propagation constant | 2.76e−8 | 4.58e−11 | 1e−4 |
| Jacket 1 heat | 2.91e−7 | 5.76e−10 | 1e−3 |
| Jacket 2 heat | 3.83e−7 | 8.06e−10 | 1e−3 |
| $\partial C/\partial D$ | 1.51e−6 | 3.51e−9 | 1e−3 |
| $\partial C/\partial\mathrm{Re}\,e_1$ | 2.91e−7 | 5.77e−10 | 1e−3 |

Treat the mesh changes as empirical resolution estimates. The much smaller
disagreements between solvers do not establish that many accurate digits.
Both codes derive impedance and propagation from the same quasi-TEM
relations. This is evidence for the electrostatic cross section alone.
It leaves dispersion, ends, radiation and agreement with measurements open.

## Reproduce

From the repository root the first command needs only the standard library.
The second recomputes the data with NumPy and SciPy. The third compares
those new values to the independent angular calculation.

```sh
python -m experiments.lab.cross.check experiments/lab/transverse/results.csv
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -m experiments.lab.cross.study .build/cross
python -m experiments.lab.cross.check --directory .build/cross experiments/lab/transverse/results.csv
```

## How the calculation works

[The reference](fem.py) solves $\nabla\cdot(e\nabla\phi)=0$ with
piecewise complex relative permittivity $e$, left and right core
potentials $+1$ and $-1$ V, and reflection symmetry about the line of
centers. It resolves the electric field throughout both jackets and the
surrounding air. No outer wall or angular series is needed.

Use bipolar coordinates in air. For the equal bare case see
[Boulé, section IV and problem 14](https://arxiv.org/pdf/2305.11827).
Set $s_i=\operatorname{asinh}(f/b_i)$ and $X_i=\sqrt{f^2+b_i^2}$
with $X_1+X_2=D$. The map

$$
(x,y)=f\frac{(\sinh u,\sin t)}{\cosh u-\cos t},
\qquad -s_1\le u\le s_2,\quad 0\le t\le\pi
$$

covers the upper half of the exterior. The circles have centers
$-X_1,X_2$. Infinity maps to the single point $(0,0)$ with a free
potential. The equal metric scales cancel in the Dirichlet integral.

Each jacket joins the air at the same angular nodes. Use log radius
as its local $u$ coordinate over a width $\log(b_i/a_i)$. Continue
the air boundary angle radially. The ratio of physical polar angle to
coordinate angle increments is $w_i=\sinh s_i/(\cosh s_i-\cos t)$.
For each region form a real stiffness matrix $A_i$ from

$$
2\int\left(w_i\phi_u\psi_u+w_i^{-1}\phi_t\psi_t\right)\,du\,dt
$$

with $w=1$ in air. The factor two restores the lower half. Shared
interface nodes enforce potential continuity. Normal displacement
continuity follows weakly from assembly of $K=\sum_i e_i A_i$.

| Mesh | Degree | Angular cells | Air cells across strip | Cells across each jacket |
|---|---:|---:|---:|---:|
| Coarse | 3 | 8 | 3 | 1 |
| Medium | 4 | 12 | 5 | 2 |
| Fine | 5 | 18 | 7 | 3 |

Continuous tensor-product elements use Legendre–Lobatto nodes and degree
plus six Gauss points per axis. Angular knots are $t=\pi x(1+3x)/4$ on
uniform $x\in[0,1]$. The fine problem has at most 5,824 free potentials.

## Reactions, heat and derivatives

For nodal solution $v$, sum $\epsilon_0 K v$ on each metal boundary to
get $Q_1,Q_2$. Use $C=Q_1/2$. For each region let $I_i=v^*A_i v$.
The recorded electric energy $W_i=\epsilon_0\operatorname{Re}(e_i)I_i/4$
is a field diagnostic at one frequency. A dispersive stored energy would
require more material information. The heat is
$H_i=-\omega\epsilon_0\operatorname{Im}(e_i) I_i/2$.
On the fine grids, fractional discrepancies were at most 3.62e−12
for charge neutrality, 2.89e−12 for $\sum W_i=\operatorname{Re}C$
and 8.26e−12 for $\sum H_i=2G$ in these voltage units.
These identities test consistency within one discretization.

The symmetric form $C=\epsilon_0 v^T K v/4$ is stationary for fixed
terminal voltages. Its derivative uses $v^T(\partial K)v$ without a
conjugate. For the material slope, $\partial K=A_1$. For spacing,
differentiate the air strip width with $d(s_1+s_2)/dD=1/f$ and both
jacket metrics with $ds_i/dD=X_{3-i}/(Df)$.

## Independent controls

The [additional checks](controls.csv) include reversing a single-jacket
pair, increasing the quadrature from 11 to 17 points per axis, and
re-solving the unequal pair at two centered step sizes for each slope.
The smaller steps gave relative slope discrepancies below 2e−8.

A transparent-jacket test also checks the **material derivative** in closed
form. Keep the two jackets on the mesh and set $e_1=e_2=1$. Recompute the
bipolar map using metal radii, writing its width as $S$ and focal distance
as $f_0$. Then $C=2\pi\epsilon_0/S$ and $dC/dD=-C/(S f_0)$.
Let $p,q$ be the distances from the first metal center to the two foci,
ordered so $p<a_1<b_1<q$. The bipolar coordinate is the log ratio of
distances to the two foci. Integrating its squared gradient over polar
angle at radius $r$ gives $2\pi[(r^2-p^2)^{-1}+(q^2-r^2)^{-1}]$.
Integrating against $r\,dr$ over the first annulus gives

$$
\left.\frac{\partial C}{\partial e_1}\right|_{e_1=e_2=1}
=\frac{\pi\epsilon_0}{S^2}
\log\frac{(b_1^2-p^2)(q^2-a_1^2)}
               {(q^2-b_1^2)(a_1^2-p^2)} .
$$

On the transparent version of the closest pair this integral gives
7.89469 pF/m per unit relative permittivity. The finite-element result
differs by 8.76e−13 in relative terms.
