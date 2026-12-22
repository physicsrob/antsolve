# Current crowding on round conductors

[Circular cross section](../../experiments/physics/pair/README.md) ·
[Finite line](../../experiments/physics/coupled/README.md) ·
[Unequal-arm doublet](../../experiments/physics/doublet/README.md)

**Try one additional current distribution that follows the gap.** Keep the
two physical wires and solve independently for their currents. Compare this
distribution against several Fourier harmonics on the same metal.

## What the existing results tell us

Antsolve's [cylinder correction](../../antsolve/solvers/integrals/cylinder.py#L39)
approximates the mean static interaction between rings. Its
[axial trial functions](../../antsolve/solvers/sinusoidal.py#L97) cannot move
current toward a neighbor. In the [open-line study](../../experiments/solvers/default/README.md#closely-spaced-line)
the inferred impedance was 101.90 Ω against an ideal 53.23 Ω at 1.1 diameters
between axes. Doubling the axial resolution moved the estimate less than 1%.
Burke's [NEC-5 validation, figures 2.1.6–7](https://www.scribd.com/document/628476707/NEC5-Validation-Manual-092419)
shows the improvement from resolving each cylinder as a surface.

## How much can one harmonic recover?

Take infinite, parallel, perfectly conducting cylinders of radius $a$ and
axis spacing $D=2ax$ in air. Measure $\phi$ from the facing point.
For differential transverse electromagnetic (TEM) propagation, the static
electric solution fixes the transverse profile and the traveling wave gives
$\mathbf H=\hat z\times\mathbf E/\eta_0$. From
[Boulé, equations 39–40](https://arxiv.org/pdf/2305.11827#page=6), the
normalized charge and axial current share the shape

$$
P_q(\phi)=\frac{1-q^2}{1-2q\cos\phi+q^2}
=1+2\sum_{m\ge1}q^m\cos(m\phi),\qquad
q=e^{-\operatorname{acosh}x}.
$$

Here is a transverse Galerkin estimate derived for this study. Give the
cylinders opposite line charges of magnitude $\lambda$ with normalized
profile $1+2t\cos\phi$. Set $h=a/D$. In units of $\lambda/(2\pi\epsilon_0)$,
the positive cylinder's self potential has cosine coefficient $t$.
Expanding the opposite cylinder's logarithmic potential
$\ln D+\ln\lvert1-h(e^{j\phi}+e^{j\theta})\rvert$ and averaging over its
source angle $\theta$ with the same profile gives mean
$\ln D-ht$ and cosine coefficient $-h-h^2t$. Adding the self mean
$-\ln a$ cancels the arbitrary length reference. Setting the net cosine to zero gives
$t=h/(1-h^2)$. By symmetry the voltage difference is twice the mean.
Using $Z=V/(c\lambda)$ gives the following predictions.

| Normalized impedance $\pi Z/\eta_0$ | Error at $x=2$ | Error at $x=1.1$ |
| --- | ---: | ---: |
| Uniform, $\ln(2x)$ | +5.3% | +78% |
| One cosine, $\ln(2x)-1/(4x^2-1)$ | +0.20% | +19% |
| Exact, $\operatorname{acosh}x$ | — | — |

At $x=1.1$ the cosine estimate also undershoots the exact slope
$1/\sqrt{x^2-1}$ by 31%. There is a local warning too. On the back of
the cylinder the approximate profile is $1-2t$. It reverses sign for
$1<x<(1+\sqrt{2})/2$, while the exact profile stays positive.
These are analytic cross-section comparisons.
The finite line adds ends, drive width and kernel errors.

## A reduced surface experiment

Start with equal, straight, separated tubes in free space. Alongside the mean,
sine and cosine, try this axial profile on each conductor.

$$
B_q(\phi)=\sum_{m=2}^{\infty}q^{m-2}\cos(m\phi)
=\frac{\cos(2\phi)-q\cos\phi}{(1-q)^2+4q\sin^2(\phi/2)}.
$$

One free amplitude captures the entire higher harmonic tail of the ideal
profile. Retain independent hoop current, including the periodic angular
primitive of each zero-mean shape. Enforce
$j\omega\rho_s=-\partial_z K_z-a^{-1}\partial_\phi K_\phi$
by sharing axial traces and reconstructing hoop modes from charge as in the
[research prototype](../../experiments/bends/surface.py#L157).
Let $U$ map reduced coefficients into a resolved Fourier basis. Project its
matrix and drive to $U^TAU$ and $U^Tb$ to isolate basis error before
changing integration.
Test both tangents and radiate from the same surface. Replace the existing
mean interaction there to avoid counting it twice. Grade angular quadrature
toward the gap.

This is **moderate difficulty** in the existing tube experiment and **high**
for general antennas. Near contact the profile narrows sharply. Bends, several
neighbors or varying gaps require additional modes and derivatives of the
moving frame. Use [explicit triangles](../../experiments/bends/triangles.md)
as an independent discretization, refining both geometry and current.
[Dommisse et al.](https://research.chalmers.se/en/publication/541355)
demonstrate a related reduction on triangular meshes.

This first study assumes perfect metal. The existing [internal impedance](../../antsolve/kernels/loads.py#L59)
depends on a single wire. In a later study, check conductor loss against
[Patel et al., §4.1](https://arxiv.org/pdf/1303.5452#page=9). At small skin
depth the differential pair's resistance rises by a factor
$x/\sqrt{x^2-1}$ over two isolated wires.

## Decision test

1. Recover the exact cross-section impedance and spacing derivative with
   the enriched basis. Differentiate $U(q)$ at fixed mesh topology and order.
2. Repeat the [open-line probe](../../compatibility/validation/README.md#open-two-wire-line)
   at $x=1.1, 2, 5$ with fixed physical drives. Refine axial cuts, angular
   quadrature and reference modes separately. Reject the reduction if it
   misses the resolved surface estimate by over 1% or its nonzero spacing
   slope by over 5%. Check slopes with centered differences. These are
   proposed targets.
3. Repeat the [unequal-arm doublet](../../experiments/bends/sensitivity.md#what-a-symmetric-objective-cannot-see).
   Arm exchange must reverse common current and preserve impedance. A local
   TEM impedance alone cannot predict that current. Keep the
   [spacing warning](../../antsolve/solvers/accuracy.py#L120) outside demonstrated coverage.
