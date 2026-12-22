# When a dielectric wall gives the wrong material slope

A wall filled with air should disappear. Give it a little dielectric
contrast and its scattered field has a calculable first derivative. At
71 kHz one coarse model predicted the **wrong sign** despite solving
its matrix to a relative residual of $1.3\times10^{-11}$. The correction
now used in Antsolve restores the sign. With eight cells across the wall concentrated
near the source, both the material and heat slopes come within 0.46% of
the volume reference.

## What changed

The low-level transmission matrix and its PyTorch wrapper now accept
an explicit option.

```python
from antsolve.solvers.joint import solid, gradients
from antsolve.solvers.joint.types import K_PER_HZ

k = 71_000 * K_PER_HZ
wall = solid.box((0, 0.301, 2.5), (1.2, 0.15, 2.4), (4, 1, 8))
matrix = solid.matrix(wall, k, 1, order=8, loop_correction=True)
```

For a live complex scalar permittivity, use
`gradients.dielectric(wall, k, epsilon, order=8, loop_correction=True)`.
The low-level default is false for reproducing the earlier studies.
Following [the assembled tests](../loops/README.md), Antsolve now enables
it in both the cached and differentiated surface solves. Deck handling
is unchanged. The option acts on the dielectric body's self interaction.
It requires an outward, connected, closed surface.

## Where the sign error enters

The transmission matrix has electric and magnetic test rows for the
edge currents $J$ and $M/\eta_0$. Its magnetic coupling blocks are $K$
and $-K$. A continuous linear vertex potential $\psi$ generates the
divergence-free vertex current $n\times\nabla_S\psi$. Let $X$ map the
potential to its signed edge fluxes, dropping one constant gauge.
Testing this current against another vertex current gives

$$
 (X\phi)^T K(\kappa) (X\psi)
 =-\frac{\eta_0\kappa^2}{4\pi}\int_S \phi\, n\cdot
 \int_S \frac{e^{-i\kappa |x-y|}}{|x-y|}\,
       (n\times\nabla_S\psi)(y)\,dS_y\,dS_x ,
$$

where each medium uses $\kappa=k\sqrt{\epsilon_r}$. The
[closed-surface derivation](../../field/low/README.md#why-the-exact-static-term-vanishes)
uses surface integration by parts and vanishing surface divergence.
In particular the **static** term of this matrix block is exactly zero.
A small error integrating that term becomes important as the physical
coupling falls like $k^2$.

The [native rule](../../../antsolve/solvers/joint/_integrals.cpp) collects
$C=X^T K^q(0)X$ for the same quadrature $q$ in the first medium's
assembly. Nearby triangle pairs already have the static gradient.
Distant pairs accumulate $-(x-y)/|x-y|^3$ at the existing sample points.
[The correction](../../../antsolve/solvers/joint/_loops.py) solves on
both sides with the grounded graph Laplacian $L=X^T X$ and forms

$$
 \Delta = X L^{-1} C L^{-1} X^T .
$$

This is the minimum Frobenius norm change in edge coordinates that
removes the static vertex defect. Both media contribute the same term.
Subtract $2\Delta$ from the upper right block and add it to the lower
left. The real symmetric update to each block preserves signed transpose
reciprocity. The total change is skew-Hermitian, so the real work of any
imposed current stays fixed. The current obtained by solving the system
can still change substantially.

The correction depends on geometry and quadrature only. The direct
partial $Z_{\epsilon}$ stays fixed. For $Zu=b$, the derivative of the
**solution** changes through $u_\epsilon=-Z^{-1} Z_\epsilon u$.
No frequency switch is needed. The projection uses vertex-sized dense
solves and 128-edge tiles for the matrix update.

## TEM reference

The [prescribed two-line TEM field](../../field/wall/study.py) illuminates
a 1.20 × 0.15 × 2.40 m wall. At $\epsilon_r=1$, with peak phasors
and $D=\mathrm{diag}(I,-I)$, the reaction $R=-b^T D u$ has slope

$$
 S=\frac{\partial R}{\partial\epsilon_r}
   =-\frac{i k}{\eta_0}\int_V E\cdot E\,dV.
$$

The heat slope along $\epsilon_r=1-i\tau$ is
$k\int_V |E|^2\,dV/(2\eta_0)$.
[The independent volume rule](../../field/wall/control.py) integrates
the known incident field, analytically in width and height. Doubling
the number of thickness intervals from 128 to 256 changes $S$ by less
than $8\times10^{-10}$ relative.

At 71 kHz the exact imaginary slope is −230.47 nVA per unit permittivity.
At order 8 on the uniform 4 × 1 × 8 wall, the original calculation gives
+28.38 nVA and the corrected one gives −212.17 nVA. Centered differences
of the corrected reaction at steps 0.002 and 0.001 agree with the direct
slope to $1.2\times10^{-6}$ and $3.6\times10^{-6}$ relative.
These check differentiation. The volume rule checks the physics.

| Mesh | Order | Original slope error | Corrected slope error | Original heat slope error | Corrected heat slope error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform 4 × 1 × 8 | 8 | 112.32% | 7.94% | 216.09% | 7.94% |
| Uniform 4 × 1 × 8 | 12 | 7.35% | 7.94% | 7.19% | 7.94% |
| Centered 8 × 1 × 8 | 8 | 7.10% | 0.456% | 115.66% | 0.456% |
| Centered 8 × 1 × 8 | 12 | 0.217% | 0.450% | 2.15% | 0.450% |

The [centered grid](../../field/wall/control.py) concentrates cells
along $x$ near the source. At order 12 the original slope happens
to be closer to the volume reference. The order 8 to 12 change on
that grid falls from 7.31% to 0.0057% for the material slope and from
111% to 0.0057% for the heat slope. The mesh still controls how closely
these stable results approach the physical answer.

## Global cycles and high frequencies

On the [torus control](../../field/low/topology.py), 39 vertex curls
span part of a 41-dimensional divergence-free space. Two independent
circulations have **376.7374 Ω** mutual coupling in the two-medium
matrix at $k=10^{-7}$ rad/m. The correction preserves that value.
It reduces the local loop block norm from 0.2053 Ω to
$8.3\times10^{-13}$ Ω. A 0.0078 Ω residual between local and global
loops remains. A projector onto every divergence-free current would
also remove the physical coupling between global cycles.

At 50 MHz and 160 MHz the uniform wall is 0.40 and 1.28 wavelengths
tall. At order 12 the correction changes the material slope by at
most 0.0028% and the heat slope by at most 0.00028%. Absolute accuracy
still depends on resolution. For example, at 160 MHz the heat slope
remains about 10.16% below the exact volume prediction.

We also compared forward and backward scattering of an $x$-polarized
plane wave on a sphere with $\epsilon_r=4-0.2i$, radius 0.1 m, and
an 80-face polyhedron scaled to enclose the same volume. The
[analytical Mie expansion](../../physics/boundary/reference.py) and
finite differences of that expansion give independent targets.
The largest change caused by the correction was below
$8\times10^{-11}$ relative over these cases.

| $ka$ | Worst corrected field error | Worst corrected material slope error |
| ---: | ---: | ---: |
| 0.001 | 0.00947% | 0.0236% |
| 1 | 0.185% | 0.449% |
| 2 | 2.70% | 2.43% |
| 3 | 10.73% | 11.86% |

The regular sphere mesh has a particularly small static defect.
The asymmetric wall supplies the more demanding test of this
correction. Neither case establishes a general error bound.

## Independent check of the dynamic coupling

[direct.py](direct.py) tests all 81 combinations of vertex hats on
opposite ends of a 1.2 × 0.7 × 0.5 m box divided into 3 × 2 × 2 cells.
Their supports are at least 0.4 m apart. For both air and the
$4-0.2i$ interior it integrates the original curl kernel and the
scalar identity above. The code uses four-dimensional Gauss quadrature
on triangle pairs, without the production Green function, analytic
singular terms or triangle integration rules.

The scalar calculation changes by less than $3\times10^{-13}$
relative between orders 8 and 12. The table compares the Frobenius
norm errors against the order 12 scalar calculation.

| Free-space $k$ (rad/m) | Direct curl | Original operator | Corrected operator |
| ---: | ---: | ---: | ---: |
| 0.001 | 6.52 × 10⁻⁸ | 0.730 | 8.76 × 10⁻⁸ |
| 0.2 | 1.40 × 10⁻¹² | 1.73 × 10⁻⁵ | 7.90 × 10⁻⁸ |
| 2.5 | 1.29 × 10⁻¹⁴ | 2.22 × 10⁻⁷ | 2.21 × 10⁻⁷ |

The direct curl also subtracts large static contributions at low $k$.
The scalar formulation factors out $\kappa^2$ before integration.

## Recommendation and limits

Use the optional correction when investigating electrically small
closed dielectric bodies. It fixes a specific failure in the magnetic
coupling. It leaves mixed global periods, charge cancellation in the
electric blocks, spatial discretization error and other quadrature
errors to separate checks. At very low frequency, forming loop
responses from the edge matrix will eventually lose precision.

For a new geometry, compare quadrature orders at fixed mesh and then
refine the mesh separately. A small solve residual or nearly vanishing
air scattering can coexist with a bad material derivative. The
[previous study](../../field/low/README.md#production-recommendation)
shows how to compare the defect with the loop reactance. The subsequent [assembled checks](../loops/README.md) cover conductors,
coupled bodies, strong material contrast and ground. All checks here are
analytical comparisons or numerical consistency tests. No laboratory
measurements were used.

## Reproduction

From the repository root, use one BLAS thread and the research
environment with SciPy and a C++17 compiler. The last command requires
only the Python standard library.

```sh
python -m unittest tests.joint.test_static
python -m experiments.lab.static.check --refresh
python -m experiments.lab.static.direct
python -B -S -m experiments.lab.static.replay
```

[check.py](check.py) also accepts individual case names. Use
`--write` to resume missing cases. The [replay](replay.py)
reads [the TEM, sphere and torus results](measurements.json)
and the [direct integration record](direct.json).
