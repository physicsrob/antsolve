# Piecewise-linear wire control

[rooftop.py](rooftop.py) tests the [mesh study's Galerkin proposal](../../compatibility/validation/mesh/formulation.md) with a separate basis and reduced kernel. It uses the existing topology, wavelength, geometry and voltages. It computes all reactions independently. A comparison to NEC-2 changes several choices together. Use another solver with the same piecewise-linear basis and drive when isolating the kernel.

```python
from compatibility.validation.ladder import doublet
from experiments.galerkin.rooftop import solve
from antsolve.kernels import Plan

p = Plan(doublet(5, 7, spacing=0.05))
result = solve(p, p.geometry())
impedance_ohm = 1 / result.feed_current
```

## Current and drive

The experiment covers unloaded wires in free space at one frequency, with a single common radius. Each joint connects two segments. Every open tip has zero current, so even a disconnected wire needs at least one internal joint. Branches require a larger space of currents at the junction.

Each column of `projection(p)` is one rooftop. Its coefficient in amperes is positive in the lower-index segment's local direction. The other segment gets the same sign for an end-to-start joint and the opposite sign for two starts or two ends. This enforces current continuity through a bend. Rows are consecutive start and end currents for each segment. Columns follow the order of their first nonzero row.

Each segment voltage $v_i$ represents an impressed field $v_i/h_i$ along the full segment of length $h_i$. Both endpoint functions integrate to $h_i/2$, so each receives $v_i/2$ before projection. For the 1 V profile the feed current is $\sum_i (v_i/1\,\mathrm{V})^*\bar I_i$ with $\bar I_i$ the mean of the two local endpoint currents. This equals the dot product of the conjugated projected right-hand side and the solved coefficients divided by 1 V. To hold a fixed physical drive when splitting an element, divide its voltage between the children in proportion to their lengths.

## Pair integral

Use length in wavelengths, $k=$ `NEC2.two_pi` and $\eta=$ `NEC2.eta`. For every pair, including self and mutual terms, use $R=\sqrt{\lVert x-y\rVert^2+a^2}$ with wire radius $a$. Each entry of `segment_blocks(p, g)` is the reaction in ohms between two local endpoint functions.

$$
Z_{i\alpha,j\beta} =
\frac{\mathrm j\eta}{4\pi k}
\int_i\!\int_j
\left[k^2 (\hat t_i\cdot\hat t_j)N_\alpha N_\beta
- N_\alpha' N_\beta'\right]
\frac{\exp(-\mathrm j kR)}{R}\,dy\,dx.
$$

Here $N_0,N_1=1/2\mp x/h_i$ in local coordinates centered on the segment. Primes denote derivatives along that segment. The derivative product is constant. Summing all four shape products gives one, so the same four quadrature moments suffice for the derivative term. Array axes are observer, source, observer end and source end. Flatten the local axes next to their respective segment axes. Then the assembled matrix is $P^\mathsf{T} Z P$ for projection $P$. Interchanging source and observer transposes the complex reaction.

For midpoint separations above twice the longer length, both integrals use an affine Gauss–Legendre rule. For closer pairs, use the longer span as source. At each observer point let $z$ be its axial projection on that span and $\rho$ its perpendicular distance with $a$ added in quadrature. Setting $y=z+\rho\sinh u$ gives $R=\rho\cosh u$ and $dy/R=du$. This resolves the narrow peak even at length-to-radius ratio 2000. Subdivide the transformed interval into panels of width at most 1.25.

Bisect observer panels until their length fits within the softened distance from their midpoint to the nearest source end and their transverse extent fits within $\rho$. Only integration nodes change. The wire cuts and unknown count stay fixed. `order=12` sets the Gauss order per panel in both directions. Differentiation passes through the integrals and solve with fixed topology and discrete quadrature choices.

## Checks and limits

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m unittest tests.test_galerkin_rooftop`. The tests check static primitives, the first term from the phase, finite-frequency skew interactions, order convergence, continuity, drive projection, rigid motions and a bend-angle derivative. Bisecting a doublet also gives a strong algebraic check. Every coarse rooftop is a linear combination of finer rooftops, so restricting the refined matrix and right-hand side must recover the coarse integrals.

Quadrature convergence establishes accuracy for the chosen integral. The common softened kernel is an approximation to a conducting wire. On very short segments its current can be sensitive to refinement. A power comparison against a centerline radiation integral also tests the difference between its radiation operator and the softened reaction.
