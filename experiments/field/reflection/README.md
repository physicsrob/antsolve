# Testing currents against the field returned by the earth

A detached metal part feels a reflected field from its own currents as well
as from its neighbours. The [reflection operator](../../../antsolve/solvers/joint/_reflection.py)
adds both reactions to the free-space equations. The tests below prescribe
the electric currents first, so changes in a solved antenna current cannot
hide a wrong sign or a missing interaction.

At 300 MHz the installed order-10 operator gave the following differences
against the independent spatial calculation for the two open panels at
12 mm clearance. The slope raises both panels at once. Balance compares
the total work against separately archived fluxes for every current
combination.

| Ground | Worst reaction | Worst slope | Minimum work at 1 A norm | Relative imbalance |
| --- | ---: | ---: | ---: | ---: |
| Air continuation | 0 | 0 | 1.909 mW | 8.74e−14 |
| Perfect plane | 3.13e−9 | 9.76e−9 | 86.41 µW | 2.46e−12 |
| Soil | 4.25e−8 | 1.82e−8 | 12.98 mW | 2.91e−7 |
| Seawater | 3.10e−9 | 9.71e−9 | 19.28 mW | 3.50e−10 |

Both reaction and slope columns give relative errors. Raising the
integration order from 10 to 14 moved any entry by at most 4.17e−8
relative. For the separate square at 3 mm, the largest reaction and
slope errors were 1.28e−9 and 1.11e−10.

## One batch of plane waves

Use peak phasors with $e^{+j\omega t}$. For horizontal direction $d$ and
$u=\sqrt{1-\mu^2}$, let $B_i(d)$ be the two rows of the downward
[current transform](../../../antsolve/solvers/joint/_ground_modes.py)
on body $i$. The rows use $s=\hat z\times d$ and
$p^-=-\mu d-u\hat z$. The receiver uses the opposite azimuth with
the sign of its first row reversed. For a wave of weight $w$, its
contribution to the tested electric reaction, in ohms, is

$$
Z^r_{ij} \mathrel{+}=
\frac{\eta k^2}{4\pi} \,
B_i(-d)^T\,\operatorname{diag}(-r_s,r_p)\,B_j(d)\,w .
$$

Integrate over $0<\mu<1$ and then $\mu=-jx$ for $x>0$. Include the
azimuthal mean in both weights and the factor $j$ in the second integral.
An ordinary transpose preserves the propagation phase. For a self block
the opposite wave gives the transpose of the same matrix contribution.
One matrix product for half the rays and a final sum with the transpose
recover the full block. For different bodies the assembler computes every
direction for the lower block and the solve uses reciprocity for the upper.

## Electric and magnetic surface currents

For a detached solid the exterior currents are $J$ and $M/\eta$.
The downward polarizations of the [equivalent source](../../../antsolve/solvers/joint/_equivalent.py)
are

$$
C = \begin{pmatrix} B_s & -B_p \\ B_p & B_s\end{pmatrix}.
$$

Use $C$ in place of $B$ on each solid. Then multiply the receiver
rows by $S=\operatorname{diag}(I,-I)$ to test $[-E,-\eta H]$.
For a metal $S=I$. With this convention $Z^r_{ji}=S_j (Z^r_{ij})^T S_i$.
A self interaction must include its transpose **before** the receiver
sign is applied. In reverse differentiation the same sign acts on the
test transform before the seed contraction.

An independent perfect-plane check uses four detached bodies, a curved
tube, a sheet and two asymmetric tetrahedra. Let $R$ reflect the
geometric coordinates across the plane. The electric image is $-R J$
and the magnetic image is $+R M$. Free-space integration against these
sources and their rigid-motion derivatives checks both polarizations.
A separate soil test exchanges the two solids, compares the adjoint with
a correlated tangent and compares that tangent with fresh displacements.

These are the largest [relative Frobenius differences](images.csv) across
all applicable pairs for a solid receiver, using angular order 10 and
free-space image integration order 9. The slope uses different translation
vectors for each body, so it probes horizontal and vertical motion together.

| Receiver | Source | Reaction | Slope |
| --- | --- | ---: | ---: |
| Electric | Electric | 4.48e−10 | 2.85e−9 |
| Electric | Magnetic | 1.83e−10 | 5.22e−10 |
| Magnetic | Electric | 1.83e−10 | 9.05e−10 |
| Magnetic | Magnetic | 4.48e−10 | 1.22e−9 |

## Translating bodies

Let $v$ denote a shift direction in metres. The product rule multiplies the
integrand by

$$
jk\left[u d\cdot(v_{j,xy}-v_{i,xy})-\mu(v_{i,z}+v_{j,z})\right].
$$

Moving both parts parallel to the plane cancels exactly. Moving both
up by the same amount doubles the vertical phase derivative. The
geometry, basis and quadrature are fixed during this derivative.
A fresh calculation may choose different integration intervals, so the
[tests](../../../tests/joint/test_reflection.py) also compare a fresh
centered displacement, including correlated shifts of a tube and a sheet.

Reverse differentiation contracts a complex seed $Q$ against the two
transforms for each ray. For one polarization the contraction before
weighting is $B_i(-d)\,\overline Q\,B_j(d)^T$. Multiply by the phase
derivative and take the real part. Both opposite rays enter even on a
self block, so the seed can be nonsymmetric.

The forward call retains fixed geometry and positions for differentiation.
A tangent or adjoint recomputes the spectrum in batches of at most 256
directions. Two polarizations give at most 512 rows of transform data.
Matrix products use strips of at most 512 test coefficients. The largest
temporary arrays therefore grow linearly with the number of unknowns for
a single seed. The requested dense reaction and any requested tangent
still require quadratic storage. A batched Jacobian needs output storage
for each direction. Nested differentiation is outside this implementation.

## Reproduction

Run from the repository root.

```sh
python -m unittest tests.joint.test_reflection
python -m experiments.field.reflection.study
python -m experiments.field.reflection.replay
python -m experiments.field.reflection.images --write
python -m experiments.field.reflection.images
```

The replay and the final command read the recorded values with the
standard library. The metal checks use the
[previous panel protocol](../../assembly/ground/protocol.md),
including its magnitude floors for small entries. Compare the largest
per-entry relative differences for the complex reactions and common
height slopes. Use the archived spatial dyad on both 12 mm high panels.
For the single 3 mm high square, use the explicit weak image for a
perfect conductor and the [exact square transform](../../assembly/ground/lossy.py)
for lossy media. The latter comparison shares the angular formulation.

The total work form combines the reflected matrix with the independent
real free-space resistance matrix. Compare its Hermitian part with the
archived sum of sky, transmitted propagating and transmitted evanescent
power for every complex drive, down to the protocol's work floor.
The integrated tests also include a curved tube and its exact PEC image,
with independent signs for axial, hoop and charge coefficients.

These checks apply to detached open conductors and homogeneous solid
boundaries in air above a single homogeneous planar half-space.
The angular calculation has finite
[work limits](../../../antsolve/solvers/joint/_spectrum.py). Near contact,
large spans relative to clearance can exceed them. The assembler reports
that failure. Ground contact and buried conductors require additional
models. These prescribed-current calculations isolate the exterior
operator. A driven assembly also requires the interior response of each
solid and a separate energy check.
