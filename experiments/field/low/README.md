# Removing the static magnetic quadrature error

At 71 kHz, a coarse wall model gives the wrong sign for the change in
reaction with material permittivity. Its linear solve residual is only
$9.2\times10^{-12}$. Removing a static term that vanishes analytically
restores the sign and reduces the variation in predicted heating across
quadrature orders from 34% to 0.00051%. At 7.1 MHz the correction has
little effect on this wall. This is a research prototype. All installed
solver code and the [original controls](../wall/loops.py) stay unchanged.

## Why the exact static term vanishes

Use the solver's signed edge fluxes in amperes on a connected, closed,
outward-oriented triangular surface. Let $V$ be the edge by vertex incidence
matrix in [loops.py](../wall/loops.py). For a continuous piecewise affine
scalar $\psi$, $V\psi$ is the edge vector of the current
$J_\psi=n\times\nabla_S\psi$. Its surface divergence vanishes. Fluxes on
each triangle add to zero and the current leaving one face enters its
neighbor. Adding a constant to $\psi$ leaves this current unchanged.

Write $G_k(x,y)=e^{-ik|x-y|}/|x-y|$, $k=k_0\sqrt{\epsilon_r}$,
$A=\int_S G_k J_\psi\,dS_y$ and $H=\nabla\times A$. The tested upper
right magnetic block for **one** medium is $K$. Integration by parts on
the closed surface gives

$$
\begin{aligned}
(V\phi)^T K(k) (V\psi)
&=\frac{\eta_0}{4\pi} \int_S J_\phi\cdot H\,dS_x \\
&=-\frac{\eta_0}{4\pi} \int_S \phi\, n\cdot(\nabla\times H)\,dS_x \\
&=-\frac{\eta_0 k^2}{4\pi}\int_S \phi\, n\cdot A\,dS_x .
\end{aligned}
$$

Indeed, $\nabla\cdot A=0$ by the source surface divergence identity, and
$-\nabla^2 A=k^2 A$ on either side. The normal curl traces agree since
the jump of tangential $H$ is a rotated divergence-free current with
zero surface curl. Equivalently, take the average of the two traces in
the second line. The signs correspond to a bilinear transpose and the
stored $[J,M/\eta_0]$ unknowns.

Thus $V^T K(0)V=0$. The dynamic block generally has a nonzero $k^2$
term. Replacing the entire loop block by zero would remove physical
coupling.

## A geometry-only correction

At a fixed quadrature order $q$, let $K^q_0$ denote the magnetic block
obtained by applying exactly the existing integration rule to the
static kernel. [loops.cpp](loops.cpp) computes $C=V^T K^q_0 V$ directly,
using the existing singular static gradient for close triangle pairs
and the same product rule on $-(x-y)/|x-y|^3$ for distant pairs.
For a vertex hat the current times triangle area is minus one half
the opposite cyclic edge vector. This leaves a single triple product
per vertex pair. Coplanar pairs contribute zero.

Delete one column of $V$ to form $X$, removing the constant scalar.
Write $L=X^T X$, $P=XL^{-1}X^T$, and let $C_*$ omit the same vertex
row and column of $C$. [projection.py](projection.py) evaluates

$$
\Delta=P K^q_0 P = X L^{-1} C_* L^{-1} X^T ,
\qquad K_{\rm corrected}(k)=K^q(k)-\Delta .
$$

The two solves use a grounded graph Laplacian. Each multiplication by
$X$ is a difference of two entries. The lift gives the smallest
Frobenius norm change in the solver's edge coordinates that removes the
static loop defect. Projecting any admissible change on both sides by
$P$ fixes exactly this part. All other parts are orthogonal in the
Frobenius inner product.

The change to each medium's matrix is
$\left[\begin{smallmatrix}0&-\Delta\\\Delta&0\end{smallmatrix}\right]$.
It enters twice for the exterior plus interior operator. Since $\Delta$
is real symmetric, this update

* preserves signed transpose reciprocity,
* leaves $\operatorname{Re}(u^H Z u)$ unchanged for every complex
  current $u$ and therefore preserves the passivity test, including
  any existing violations,
* has zero derivative with respect to complex permittivity, frequency
  and rigid translations for the fixed quadrature rules here.

Solved currents, observables and their derivatives can change. The
material derivative of the operator still enters **once**. Geometry
derivatives that change shape would also require differentiating
$\Delta$.

## Controls

1. [pilot.py](pilot.py) independently estimates the static limit using
   the installed air operator at 7.1 Hz and a dense QR projector. On
   the 4 × 1 × 8 wall at order 8, the apparent transparency error
   at 71 kHz jumps from 3.63 nVA to 89.75 nVA. The small original
   answer hid a spatial mesh error.
2. [verify.py](verify.py) compares both projection methods, changes
   the grounded vertex and checks signed symmetry and work. On an
   irregular tetrahedron and a 2 × 1 × 4 thin box at orders 8 and 16,
   the largest Frobenius differences are $1.1\times10^{-13}$ Ω
   against QR and $5.6\times10^{-14}$ Ω for changing the vertex.
   The largest $\lVert V^T\Delta V-C\rVert_F$ is
   $1.4\times10^{-13}$ Ω. The work and symmetry defects are zero.
3. A second path in [loops.cpp](loops.cpp) evaluates the last line of
   the identity directly, using the scalar Green kernel and its first
   moments with vertex hats. It averages the two orientations. This
   checks the curl and the sign independently while sharing geometry,
   quadrature rules and the scalar moments of the production solver.
   On the small box, in air and in $4-0.2i$, the worst corrected
   relative discrepancy falls from $1.7\times10^{-5}$ at order 8
   to $6.9\times10^{-9}$ at order 16.
4. The tetrahedron has a special exact control. Every vertex field
   there extends to an affine function in the enclosed volume $D$.
   For affine $\phi,\psi$ with gradients $a,b$, the last integral
   above equals $a\cdot\int_D A\,dV$. By the divergence theorem
   $A=\int_D \nabla_y G_k(x,y)\times b\,dV_y$. Its volume average
   vanishes by antisymmetry under exchanging $x,y$. Thus the whole
   loop block vanishes for all $k$ on this fixture. We use absolute
   discrepancies against the scalar path, bounded by
   $9.6\times10^{-6}$ Ω at order 8 and $2.5\times10^{-9}$ Ω at
   order 16. The scalar path itself has residuals up to
   $4.8\times10^{-6}$ Ω and $1.3\times10^{-9}$ Ω respectively.

## TEM-illuminated wall

[study.py](study.py) uses the existing [source-free two-wire TEM
incident field](../wall/study.py) and the 1.20 × 0.15 × 2.40 m wall.
The wall's short dimension is along $y$. The fixed 4 × 1 × 8
surface subdivision has 176 triangles, 264 edges and 528 unknowns.
The same tested incident field drives each solve. Orders 8, 12 and
16 vary the singular integration rule at all three frequencies.

Let $b$ test the incident $[E,\eta_0 H]$ and $D=\operatorname{diag}(I,-I)$.
The reaction is $R=-b^T D Z^{-1} b$. In exact arithmetic with an
exact spatial representation, the air-filled wall disappears and
$R=0$. The [analytic controls](../wall/control.py) integrate the
incident field over the volume to get

$$
S=\partial_{\epsilon_r}R\big|_{1}
  =-\frac{i k_0}{\eta_0}\int E\cdot E\, dV,
\quad T=\partial_y S,
\quad H'=\partial_\tau P_{\rm heat}\big|_{\tau=0}
     =\frac{k_0}{2\eta_0}\int |E|^2\,dV
$$

for $\epsilon_r=1-i\tau$. The $y$ derivative translates the wall
while holding the source fixed. We divide the nonzero air residual
by $|S|$ to give it a physical scale. A separate finite-contrast run
at $4-0.2i$ compares reaction and absorbed power across rules. Those
finite-contrast comparisons measure sensitivity to the integration
rule, without claiming an exact finite-contrast reference.

At the default order and 7.1 MHz, the corrected loop block agrees with
the scalar check to $2.7\times10^{-8}$ relative in air and in the
lossy wall. The full solve changes very little.

| Quantity | Original | Corrected | Relative change |
| --- | ---: | ---: | ---: |
| Air residual divided by $\lvert S\rvert$ | 38.9143% | 38.9127% | 0.00407% |
| Material slope $\lvert S_{\rm solved}\rvert$ | 20.77830 µVA | 20.77857 µVA | 0.00127% |
| Translation slope $\lvert T_{\rm solved}\rvert$ | 215.0953 µVA/m | 215.0966 µVA/m | 0.00058% |
| Finite-loss heat | 0.4659837 µW | 0.4659825 µW | 0.00026% |

The finite-contrast complex reaction changes by 0.00237%. Relative
errors against the exact material slope, translation slope and heat
slope remain about 7.9%, 15.3% and 7.9%. The coarse wall's spatial
resolution remains a major concern.

At the same frequency and order, the ratio of smallest to largest
eigenvalue of the Hermitian work form is $-5.0\times10^{-13}$ for
the air matrix and $+3.6\times10^{-8}$ for the lossy matrix. The
tiny negative air eigenvalue is present before and after the
correction. The Hermitian difference is exactly zero in this run.
Positive heating for this drive alone could not establish passivity.

## What changes at low frequency

In air, the norm of the magnetic loop block for the two media should
fall by almost a factor of 100 for each decade of frequency. The
original orders approach different plateaus. The corrected values
follow the scalar check at all three frequencies.

| Frequency | Original order 8 (Ω) | Original order 16 (Ω) | Corrected orders 8 and 16 (Ω) |
| --- | ---: | ---: | ---: |
| 7.1 MHz | 0.7551 | 0.2961 | 0.32859 |
| 710 kHz | 0.9033 | 0.05610 | 0.0032779 |
| 71 kHz | 0.9052 | 0.05806 | 0.000032778 |

The largest relative difference from the scalar moment calculation
over both media combinations and all three frequencies is
$3.1\times10^{-6}$ at order 8 and $1.9\times10^{-8}$ at order 16.
The small air residual observed before correction at order 8 and
71 kHz is misleading. Divided by $\lvert S\rvert$, it grows from
1.58% to 38.94% after correction, while the corrected order 16 value
is 38.94% too. The exact volume controls distinguish the cases.

| 71 kHz control | Exact | Order 8 | Order 8 corrected |
| --- | ---: | ---: | ---: |
| Imaginary part of $S$ (nVA) | −230.47 | +28.38 | −212.17 |
| Heat slope (nW) | 115.24 | 364.25 | 106.08 |

Relative movement between orders 8 and 16, using order 16 as the
denominator, separates quadrature sensitivity from mesh error. Each
entry gives the original and corrected movement.

| Frequency | Material slope | Heat slope | Loaded reaction | Loaded heat |
| --- | ---: | ---: | ---: | ---: |
| 7.1 MHz | 0.00597% → 0.00177% | 0.00132% → 0.00184% | 0.0183% → 0.00765% | 0.00135% → 0.00051% |
| 710 kHz | 0.137% → 0.00185% | 0.180% → 0.00185% | 0.0653% → 0.00776% | 0.0910% → 0.00051% |
| 71 kHz | 113% → 0.00185% | 243% → 0.00185% | 12.0% → 0.00776% | 33.8% → 0.00051% |

For every frequency and order the Hermitian work matrices in air
and with loss are unchanged, including small negative eigenvalues.
At 71 kHz and order 8 the smallest eigenvalues are
$-1.97\times10^{-12}$ Ω in air and $-2.95\times10^{-12}$ Ω with
loss. A correction of reactive coupling preserves this limitation.

## Production recommendation

Prototype the projection on the dielectric self blocks, applied
consistently to both media. Keep it continuous in frequency and
permittivity so an optimizer never crosses a numerical switch.
Retain the original controls. Test electrically larger bodies,
asymmetric meshes and higher contrasts before enabling this by default.
The 7.1 MHz wall still needs better spatial resolution.

The table gives relative changes caused by correction at **order 12**.
They become material for subpercent predictions at the lowest test
frequency. The last column measures the effect on the loop equations.

| Frequency | Material slope | Heat slope | Loaded reaction | Loaded heat | Loop ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7.1 MHz | 0.00127% | 0.00038% | 0.00237% | 0.00026% | 0.00289 |
| 710 kHz | 0.00454% | 0.00783% | 0.00439% | 0.00419% | 0.0289 |
| 71 kHz | 0.639% | 0.809% | 0.214% | 0.408% | 0.289 |

**Detecting inadequate integration.** In the transparent air test,
let $B$ be the imaginary part of the upper-left block of $Z$
projected by $X^T$ and $X$. The two diagonal loop blocks have
the same positive definite reactance here.
[indicator.py](indicator.py) measures the largest absolute eigenvalue
of $2 X^T \Delta X\,w=\lambda B w$. This ratio compares the
spurious static term with loop reactance, independent of the scalar
gauge. It reaches 1.43 in the sign-reversed order 8 case. A rule
based solely on frequency would miss the dependence on quadrature,
mesh and electrical size.

For a particular drive, or when this positive metric is unavailable,
reuse the LU factors to solve $Z\,\delta u=-E u$ with $E$ the
signed change to $Z$. The predicted current perturbation
$\lVert\delta u\rVert/\lVert u\rVert$ grows from 0.073%
to 0.73% to 9.1% at order 12. The extra relative residual
$\lVert E u\rVert/\lVert b\rVert$ stays near $1.4\times10^{-5}$.
The first-order reaction estimate $u^T D E u$ needs no extra solve,
but overpredicts the 71 kHz order 8 change tenfold. Treat these
as warnings. Check the requested observables at tighter quadrature,
then refine the mesh separately and compare against physical controls.

**Topology.** The proof for vertex curls holds on any oriented
closed surface. On a genus-zero component they span all divergence-free
currents. On the [torus](topology.py) they span 39 of 41 such degrees
of freedom. Two independent currents with unit periods around the two
cycles have one-medium static coupling of 188.383 Ω at order 8 and
188.366 Ω at order 16 in the tiny-$k$ control. Projecting vertex
curls changes that coupling by less than $10^{-18}$ Ω. Projecting
all divergence-free currents would erase it. The mixed local and global
block should also vanish at zero frequency by the same test identity,
but this minimal correction leaves residuals of 0.0184 Ω and 0.00127 Ω.
Disconnected components need one scalar gauge each. An open sheet
requires separate boundary terms.

**Risks.** Static and dynamic quadrature errors can partially cancel.
Subtracting only the static defect does not guarantee a smaller error
in every quantity. At 7.1 MHz the order sensitivity of the heat slope
increases slightly. At 71 kHz the uncorrected default material slope
happens to be closer to the exact result, with a 7.35% error versus
7.94% after correction. A small physical signal, a near resonance or a
poorly conditioned solve can magnify any remaining defect.

## Integration cost and limits

For a production implementation, accumulate the real vertex block
during the existing magnetic assembly. The close contribution already
has its static gradient. Add three real accumulators in the distant
pair rule. Factor the grounded graph Laplacian once per geometry,
solve on both sides and update the two magnetic blocks in strips by
edge endpoint differences. This avoids assembling a second tiny-$k$
operator, storing a dense edge projector or taking a QR decomposition.
The geometry-only vertex block and its dense factors cost
$O(n_v^2)$ storage and $O(n_v^3)$ work with dense solves. Here
$n_v=90$, compared with 264 edges and 528 total unknowns. No timing
claim for a fused implementation follows from this research code.

At sufficiently low frequency, cancellation when recovering the
dynamic term in edge coordinates and conditioning of the electric
blocks still matter. Direct scalar weak assembly in a separated loop
basis is an option if those become limiting. These controls reach
71 kHz on a 2.4 m wall. The prescribed incident field isolates the
wall from errors in an antenna, feed, ground model or the coupling
between them.

## Reproduce

The measurements use the uncorrected operator at commit `349ea6d`
with the wall helper and controls through `5338cf0`. Rerun in a tree
with that operator to avoid applying the correction twice if it later
ships. Use one BLAS thread, the research dependencies and a C++17
compiler.

```sh
python -m experiments.field.low.pilot
python -m experiments.field.low.verify
python -m experiments.field.low.topology
python -m experiments.field.low.indicator
python -m experiments.field.low.study --refresh
python -B -S -m experiments.field.low.replay
```

The first four commands regenerate their small JSON files. The fifth
refreshes [results.json](results.json). Use `--write` in place of
`--refresh` to resume any missing orders.
The last command checks the committed records using the standard
library, reproduces the changes in observables and compares the
unmodified control with [the wall study](../wall/loops.json). Use
`--small` to replay just the pilot and the small fixtures.
