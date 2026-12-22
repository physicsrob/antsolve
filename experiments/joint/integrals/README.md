# What changes when two triangles touch?

The [self interaction](../../../antsolve/solvers/joint/integrals.py) covers
every pair of triangles on the same surface. A wire and reflector use the
electric block. A [dielectric interface](../../physics/boundary/README.md)
uses all four blocks, with one contribution from each medium. Separate
bodies instead use the [mutual interaction](../../../antsolve/solvers/joint/coupling.py).

For a triangle with area $A$ and opposite vertex $a$, use the local
current $(x-a)/(2A)$. The edge coefficient counts amperes crossing the
edge. The two triangles sharing that edge give it opposite signs. Free
edges carry zero current. The source and test integrations below are
averages over area, so only $(x-a)/2$ remains in the current term and
the integrated surface divergence is one.

## Three integrals

Write $G=e^{-jkR}/R$, $R=|x-y|$, $k^2=k_0^2\epsilon_r$ with
$\operatorname{Im} k \leq 0$. With $u=(x-a)/2$, $v=(y-b)/2$, compute

$$
S=\langle G\rangle,\quad
V=\langle G u\cdot v\rangle,\quad
K=\langle u\cdot(\nabla_x G\times v)\rangle.
$$

After taking out a common $\eta_0/(4\pi)$, the electric block is
$L=jk_0(V-S/k^2)$ and the magnetic block is
$N=jk_0(\epsilon_r V-S/k_0^2)$. The two cross terms are $+K$ and $-K$,
in that order. This sign matters in the
[coupled equation](../../../research/physics/joint.md#one-electromagnetic-problem).
The material derivative uses $\partial_{\epsilon_r}G =
-jk_0^2 e^{-jkR}/(2k)$ and includes the explicit material dependence
of $L$ and $N$. Differentiating the second expression for $N$ avoids
cancelling two large charge terms as the frequency decreases.

## Singular and smooth parts

When the centroid distance is below twice the sum of the triangle
radii, [analytic source integrals](../../../antsolve/solvers/joint/_triangles.hpp)
remove $1/R-k^2R/2+k^4R^3/24$ and their gradients. With very different
panel sizes, integrate the larger panel analytically. Otherwise average
the two directions. A clustered Gauss rule completes the outer integral.
The square collapses toward the vertex opposite the shortest edge.
If two or three shortest edges agree to relative tolerance $10^{-12}$,
average their rules with equal weight. Otherwise roundoff can choose
different nodes after [rotating the antenna](../rotation/README.md).
Raising the order raises the resolution of each rule.

The [remaining integral](../../../antsolve/solvers/joint/_integrals.cpp) uses
a symmetric triangle rule of degree six by default. At $|kR|<0.12$,
evaluate the remainder directly by a series through degree twelve in
$-jkR$. This avoids subtracting large nearly equal terms in the curl.
For a synthetic mirrored pair with gap $10^{-10}$ times the edge length,
direct subtraction gave a real cross term of 3166 Ω. The series gives
6.441 Ω, consistent with both neighboring gap checks. This stresses
arithmetic in the kernel. It establishes no accuracy for physical
contact or arbitrarily small gaps.

Refining only the outer rule leaves the smooth rule and the physical
current space fixed. Verify the observable under mesh refinement as
well, particularly for large electrical panels and high contrast.

## Independent checks

Run from the source checkout with a C++17 compiler and the normal
Antsolve dependencies.

~~~sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m unittest tests.joint.test_integrals
~~~

The [tests](../../../tests/joint/test_integrals.py) evaluate a pair of
opposite edges on an asymmetric tetrahedron. Every supporting triangle
on one edge shares a side with both triangles supporting the other.
An independent four-dimensional Duffy transformation resolves these
hinges without subtracting a kernel. A second check divides every
triangle into four children and integrates the original edge currents
across their new edges. This tests the full operator, including identical
source and test triangles, without changing the trial currents.

| Outer order | Electric entry vs Duffy | Curl entry vs Duffy | Full matrix under subdivision |
| ---: | ---: | ---: | ---: |
| 12 | 0.74 ppm | 0.40 ppm | 4.61 ppm |
| 24 | 0.015 ppm | 0.0010 ppm | 0.319 ppm |

For individual entries the unit is parts per million of the complex
reference magnitude. The last column divides the largest absolute
matrix change by the largest magnitude on the original mesh. These
are observations on one fixture, with no implied accuracy bound.

Finally, the tests feed two disjoint tetrahedra to the same-body
integrator as a single array. They compare the intervening blocks
with the separately computed interactions between bodies. Scaling
the tetrahedra in a ratio of four to one, swapping their relative
sizes and varying the separation exercises both choices of analytic
source and the far rule. At outer order 20 and mutual order 9, the
largest relative differences were 5.92 ppm for $L$ and 4.00 ppm for
$-K$. Each is normalized to its own largest mutual entry.
