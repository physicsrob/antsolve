# Testing the interaction between two dielectric surfaces

With **20 mm of air between two 80 mm cubes**, changing quadrature from
order 6 to 9 moved each interaction block by less than one part in ten
million. The largest shift in its translation derivatives was 0.61 parts
per million.

Two detached bodies communicate through the air. Each has electric and
magnetic surface currents. Prescribe those currents on one body, then test
both fields on the other. That checks the interaction independently of any
feed, material model or linear solve.

The [coupling kernel](../../../antsolve/solvers/joint/_coupling.cpp) integrates
the same two [electric-source reactions](../../joint/coupling/README.md)
$L,-K$ once. With the magnetic current divided by the air impedance $\eta$,
duality gives all four blocks

$$
\begin{pmatrix}-E\\-\eta H\end{pmatrix}_{\rm tested}
=
\begin{pmatrix}L&K\\-K&L\end{pmatrix}
\begin{pmatrix}J\\M/\eta\end{pmatrix}.
$$

The offset is target translation minus source translation. When exchanging
bodies, transpose the matrix without conjugation and negate its two mixed
blocks. Reverse the sign of each translation derivative as well.

## What was checked

Each entry below is the largest relative Frobenius discrepancy over the
four complex blocks. Compare each block to its own reference norm so a
strong electric response cannot hide an error in a weak magnetic one.
Derivatives use metres and matrix entries use ohms.

| Comparison | Matrix | x slope | y slope | z slope |
| --- | ---: | ---: | ---: | ---: |
| Tetrahedra, direct reference refinement | 5.9e−11 | 1.3e−9 | 1.5e−9 | 8.1e−10 |
| Tetrahedra, order 6 vs direct fields | 1.6e−8 | 8.0e−8 | 9.4e−8 | 4.5e−8 |
| Cubes, order 6 vs 9 | 8.8e−8 | 6.1e−7 | 6.1e−7 | 5.7e−7 |
| Cubes, order 8 vs 9 | 1.2e−10 | 8.7e−10 | 8.7e−10 | 8.0e−10 |
| Cubes, reciprocal exchange at order 6 | 2.8e−14 | 2.0e−13 | 2.0e−13 | 8.1e−15 |

On two unequal tetrahedra the [direct reference](study.py) integrates the
electric and magnetic fields against every pair of basis functions.
This retains the Hessian of the Green function in the electric field.
The installed operator instead uses the surface divergence on each panel.
The direct calculation samples each unsplit face with an 8 by 8 Gauss rule,
then a 10 by 10 rule. It estimates slopes with centered steps of 50 and
25 µm respectively. The [tests](../../../tests/joint/test_solids.py)
also integrate prescribed currents in both directions.

The second check places two 80 mm cubes 20 mm apart in air at
299.792458 MHz. Each face has only two triangles to stress the integration
over large panels spanning a small gap. Increase quadrature on this fixed
mesh and exchange source and receiver. This measures integration error.
Predicting the interaction impedance or heat also requires convergence
in the surface currents and an independent material reference.

## Reproduce

From a source checkout with NumPy, PyTorch and a C++17 compiler, run

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.joint.test_coupling tests.joint.test_solids
python -m experiments.assembly.solids.study
python -m experiments.assembly.solids.compare
~~~

The last command needs only the standard library and [saved norms](checks.csv).
