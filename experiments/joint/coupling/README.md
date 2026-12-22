# Moving two separate surfaces

A rigid translation changes the separation of every pair of source and
test points. The signed edge fluxes and their shapes in local coordinates
stay fixed. That makes it possible to differentiate both field interactions
with the same integration nodes used for the forward solve.

[Code](../../../antsolve/solvers/joint/_coupling.cpp) ·
[Python interface](../../../antsolve/solvers/joint/coupling.py) ·
[Tests](../../../tests/joint/test_coupling.py) ·
[Coupled equations](../../../research/physics/joint.md#one-electromagnetic-problem)

## What the matrix contains

Let $x,y$ be local positions relative to two triangle centroids and $c$
the global test centroid minus the source centroid. Write
$d=c+x-y$, $r=|d|$, $G=e^{-jkr}/(4\pi r)$ and $u=kr$. For edges
opposite vertices $a,b$ in the respective local frames, use $t=(x-a)/2$
and $s=(y-b)/2$. Brackets average over both triangles, each with unit mass.
Thus $t$ and $s$ include the area factors in the actual integrals.
Before applying edge signs, the two contributions from an electric
source current are

$$
L=j k \eta \left\langle (t\cdot s-k^{-2})G\right\rangle,\qquad
-K=-\eta\left\langle t\cdot(\nabla G\times s)\right\rangle .
$$

Both conductor and solid receive $L$ in their electric equations.
Only a solid receives the scaled magnetic reaction $-K$. For the return
from the solid, transpose the electric block and take the negative
transpose of the magnetic block. Neither transpose conjugates the entries.

The derivatives with respect to $c$ replace $G$ by its gradient and
$\nabla G$ by the corresponding Hessian columns,

$$
\nabla G=h d,\qquad \operatorname{Hess} G=h I+q dd^T,\qquad
h=-\frac{(1+ju)G}{r^2},\qquad
q=\frac{(3+3ju-u^2)G}{r^4}.
$$

Here the second derivative is a matrix. For numerical efficiency the curl
calculation uses $\nabla G\times(y-b)=\nabla G\times(x+c-b)$. The
derivative of the extra $c$ in this identity must also be included.

## Checks and limits

The tests directly integrate electric and magnetic fields from current
samples, without differentiating the linear current basis or using the
weak divergence term. They exchange source and observer, perturb the
separation in three directions at two step sizes, and change quadrature
on close parallel sheets. To run them from the repository root use

~~~sh
python -m unittest tests.joint.test_coupling
~~~

At the default order the code uses a 12-point symmetric rule per triangle.
It bisects the larger panel across its longest edge until the larger
centroid radius is at most 0.34 times the distance between panel centroids
and the phase change across that radius is at most 0.85 radians. These
thresholds govern sampling. They give no error bound. If sizes tie,
bisect both sides to preserve the symmetry of the quadrature.

Movement can change which pairs are split. Check sensitive derivatives
again at higher order and compare with independent position changes.
A pair requiring more than 16,384 accepted subpairs or further splitting
at depth 40 stops the calculation. Use a finer mesh near a small gap.
Contact and current transfer across a weld require different equations.
