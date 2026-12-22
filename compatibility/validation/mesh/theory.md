# Which local laws can predict mesh improvement?

**The axial field between test points explains almost all of the extra
24.665 µW radiated by the doublet.** Most of the excess appears on the
first metre of each arm, right where the wires meet the feeder. Bisection
there helps. At the top of the feeder itself, bisection makes the local
error contribution larger while improving the global balance.

The distinction matters even on a straight wire. A large positive error on
the passive spans can cancel a large negative one on the source span.
Refine only the passive spans and the power balance can get worse as those
spans improve. See the [measurements below](#what-the-integrals-show).

## Predictions before looking at validation results

The original derivation in commit `5ae8219` used Maxwell's
equations and the [wire assembly](../../../antsolve/kernels/wire.py).
The [controls](fixtures.py) are unloaded wires in free space with a voltage
drive. Use peak phasors with $e^{i\omega t}$, lengths in metres and the
outgoing Green function $G=e^{-ikR}/(4\pi R)$. Hold the drive span fixed
during refinement unless explicitly varying the excitation.

**A closed box in air checks the field evaluator.** Set
$\mathbf S=\mathbf E\times\mathbf H^*/2$. The curl equations give the
[complex power theorem, §2.7.2](https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/MIT6_013S09_chap02.pdf#page=37)
with the factor of one half included in $\mathbf S$.

$$
 \nabla\cdot\mathbf S=-\mathbf E\cdot\mathbf J^*/2
       + i\omega(\epsilon |\mathbf E|^2-\mu|\mathbf H|^2)/2.
$$

Any prescribed filament current radiates fields satisfying this equation
off its support. Charge follows from $i\omega\rho=-\nabla\cdot\mathbf J$,
including endpoint terms. A volume containing only lossless air has zero
net real flux. Every closed surface enclosing the whole antenna has net
real flux equal to the far-field power $P_\infty$. Both tests should pass
even if we double the current at fixed drive. A failure can expose
quadrature error, inconsistent field kernels or a surface crossing
sources. A box cutting a filament needs source work and a prescription for
its singular self field. Imaginary flux generally need not vanish.

**The metal boundary supplies a local test.** On a closed surface enclosing
the filaments take $\mathbf n$ pointing into air and
$\mathbf K=\mathbf n\times\mathbf H^+$. Then
$\mathbf n\cdot\mathbf S=-\mathbf E_t\cdot\mathbf K^*/2$.
For a [perfect conductor, §2.6.4](https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/MIT6_013S09_chap02.pdf#page=33)
the tangential field vanishes. Allow a prescribed tangential drive $\mathbf g$
on a feed region so the target is $\mathbf r=\mathbf E_t+\mathbf g=0$.
Integrating over sides, ends and feed gives

$$
 P_\infty-\tfrac12\Re\int \mathbf g\cdot\mathbf K^*\,dA
    =-\tfrac12\Re\int\mathbf r\cdot\mathbf K^*\,dA .
$$

Thus a large field defect can do little real work, and signed defects can
cancel. Zero local real work alone does not establish the PEC condition.
For a reconstructed filament field, $\mathbf K$ is an exterior trace.
Even on a straight cylinder $\oint H_\phi a\,d\phi$ includes displacement
current through the disk by Ampère's law. Replacing it by the line current,
omitting end surfaces or assuming zero azimuthal field near another wire
changes the test. A real feed gap needs its own boundary data.

**What the discrete solve enforces.** On segment $j$ of length $h_j$ the
recovered current is $I_j(s)=A_j+B_j\sin(ks)+C_j\cos(ks)$, with origin at
the midpoint. Use that current in amperes for work. Write $g_j=V_j/h_j$.
[Point matching, Eqs. 4-2 and 4-5](https://ntrs.nasa.gov/api/citations/19890011271/downloads/19890011271.pdf#page=42)
sets the assembled axial field at the midpoint equal to $-g_j$.
For the [ordinary kernel](../../../antsolve/kernels/electric.py) the transverse
separation in each source interaction is softened to
$\sqrt{\rho_\perp^2+a_j^2}$. For a collinear wire this gives the axial
surface field. In general each interaction can correspond to a different
observation point. The second tangential component has no equation.

To test a finite drive, extend $g_j$ uniformly over its segment. This
extension agrees with the row but the row alone cannot specify an actual
gap field. At a straight, constant-radius transition into passive wire,
the reconstructed axial field is continuous. The applied field jumps by
$V_j/h_j$. By the triangle inequality the one-sided residuals obey

$$
 \max(|r_-|,|r_+|)\ \ge\ |V_j|/(2h_j).
$$

Even perfect refinement of the passive side cannot remove this peak.
Shrinking the driven segment at fixed voltage increases the bound and
changes the excitation.

### An accounting identity in watts

Let $E_j(s)$ be the exact continuous ordinary softened field of the
*computed* current along segment $j$, with no distant-element shortcut.
Define line work $P_T=-\Re\sum_j\int I_j^* E_j\,ds/2$, midpoint input
$P_m=\Re\sum_j V_j I_j(0)^*/2$, and mean current
$\bar I_j=A_j+C_j\operatorname{sinc}(kh_j/2)$, where
$\operatorname{sinc}(x)=\sin(x)/x$. Adding and subtracting the midpoint
field gives an exact split

$$
\begin{aligned}
 P_\infty-P_m={}&(P_\infty-P_T) \\
 &-\tfrac12\Re\sum_j\int I_j^*(s)[E_j(s)-E_j(0)]\,ds \\
 &-\tfrac12\Re\sum_j h_j\bar I_j^*[E_j(0)+g_j] \\
 &+\tfrac12\Re\sum_j V_j[\bar I_j-I_j(0)]^* .
\end{aligned}
$$

The four contributions are the choice of field operator, variation between
test points, differences at test points, and averaging the feed current.
The third vanishes for exact solves with this same operator. Legacy integration,
rounded constants, KH point elements and the extended kernel can move it.
The fourth is computable without fields and need not be small if $C_j$
is large. The midpoint rule applied to line work with the assembled
operator reproduces the input by construction. Line work and the flux
through an enclosing tube are distinct integrals.

**Quantitative prediction for the straight, uniform-radius dipole.**
For any integrable current on that finite line, use the same $k,\eta$
throughout. Then

$$
 P_T=\int J_0(ka\sin\theta)\,dP_\infty,\qquad
 0\le P_\infty-P_T\le (ka)^2 P_\infty/4 .
$$

The axial operator is $-i\eta(k^2+\partial_z^2)G/k$.
Its kernel is even in axial separation, so its imaginary part drops out
of the real quadratic form even for complex currents. Its real part uses
$\Im G=-k\operatorname{sinc}(kR)/(4\pi)$. Write the sinc as the spherical
mean of $e^{ik\mathbf u\cdot\mathbf R}$. The axial derivative term together
with $k^2$ gives $k^2\sin^2\theta$. The two current integrals give the
modulus squared of $F=\int I(z)e^{ikz\cos\theta}dz$. The transverse
displacement contributes the azimuthal mean of $\cos(ka\sin\theta\cos\phi)$,
namely $J_0(ka\sin\theta)$ by [DLMF 10.9.1](https://dlmf.nist.gov/10.9.E1).
The remaining density is
$dP_\infty=\eta k^2\sin^2\theta |F|^2d\Omega/(32\pi^2)$.
The bound follows from $0\le 1-\cos x\le x^2/2$.
This small **real-power** bound concerns a fixed current. It gives no
comparable bound on reactance, pointwise fields or errors in that current.

### Consequences for refinement

1. Expect exact exterior power conservation even for a deliberately
   perturbed current. On the dipole, direct line work and the angular
   integral above should agree to quadrature accuracy. Any excess midpoint
   power discrepancy beyond the bound must involve the other terms.
2. Expect persistent feed-edge peaks even when other observables stabilize.
   An unresolved axial residual away from such edges is a plausible place
   to try a split. A large azimuthal residual near a bend or a neighbouring
   conductor may survive axial refinement because the trial currents
   cannot flow around the circumference.
3. Expect no universal ranking by local flux or residual magnitude.
   For a fixed invertible reference system $Mx=b$, a transferred coarse
   solution $y$ and a linear observable $q^*x$, the error is exactly
   $q^*(x-y)=z^*(b-My)$ with $M^*z=q$. Phase, conditioning and coupling
   to the observable matter. NEC bisection also changes neighbour supports
   and the test set. Check equal-cost splits against a fixed reference,
   including the possibility that *every* split makes the observable worse.
   Sensitivity to perturbations of a fixed matrix, change under remeshing,
   and error against the physical antenna are three different questions.

## What the integrals show

The [signed terms](evidence/theory.csv) below are in µW, rounded
individually. “Driven” and “passive” split the second term over the two sets
of segments. All rows use the original currents unless a mesh change is
shown. The [drive variants](drive.md) and three selected doublet bisections
are explanatory follow-ups chosen after seeing the main study.

| Fixture | Operator | Driven | Passive | At centers | Averaging | Far − input |
|---|---:|---:|---:|---:|---:|---:|
| Dipole | +0.036 | −455.662 | +455.840 | +0.0001 | −3.779 | −3.565 |
| Dipole 4×, single | +0.029 | −494.698 | +98.022 | +0.0042 | −3.314 | −399.957 |
| Dipole 4×, distributed | +0.035 | −137.112 | +137.151 | +0.00002 | −0.230 | −0.156 |
| Bend | +0.071 | −1373.685 | +1035.588 | +0.0048 | −8.325 | −346.347 |
| Parallel wires | +0.014 | −221.889 | +221.927 | +0.00006 | −1.918 | −1.867 |
| Doublet | +0.000001 | −15.098 | +39.764 | +0.0002 | −0.0008 | +24.665 |
| Yagi | +0.021 | −474.163 | +473.935 | +0.0001 | −3.937 | −4.145 |

**Which end of the feeder?** The [doublet terms](evidence/theory-doublet.csv)
integrate over the same physical first metre of each arm and the same first
and last metre of each feed wire. Each column sums both sides. “Other”
combines all remaining passive spans. These terms measure axial field
variation in the softened equation. The total also includes the three
smaller terms from the first table. The [fixed boxes](evidence/regions.csv)
measure exterior flux over different regions.

| Split | Arms at joint | Upper feeder | Lower feeder | Other | Driven bridge | Far − input |
|---|---:|---:|---:|---:|---:|---:|
| None | +25.753 | −0.772 | +14.671 | +0.112 | −15.098 | +24.665 |
| Arms at joint (1) | +14.826 | −1.081 | +16.023 | +0.387 | −16.489 | +13.666 |
| Lower feeder (11) | +25.280 | −0.758 | +13.555 | +0.112 | −14.961 | +23.227 |
| Upper feeder (24) | +25.704 | −1.837 | +14.803 | +0.114 | −15.234 | +23.549 |

At the bottom, the bridge and lower feeder largely cancel. At the top,
bisecting the arms reduces the dominant positive contribution. Bisecting
the upper feeder more than doubles its negative contribution in magnitude.
This local worsening helps the scalar balance. A local term identifies
where the *present* discrepancy accumulates. The response to a split
depends on the new currents everywhere.

**What the dipole checks rule out.** With the passive spans split four
ways and a single source span, −396.675 µW of the −399.957 µW deficit
comes from variation between test points. Merely averaging the source
current changes the result by 3.314 µW. Splitting the source into four
equal voltages over the same total width makes the two large variation
terms nearly cancel again.

The [direct cylinder calculation](evidence/theory-cylinder.csv) gives
three further controls.

* The axial line work shortfall is 8.11–8.12 parts per million of far power
  across the dipole runs, below the predicted 9.87 ppm bound. At order 32
  the line integral and Bessel prediction agree within $5\times10^{-16}$ W.
  Closed-tube flux also agrees with far power within $5\times10^{-16}$ W,
  even after doubling the original current at fixed voltage. In that
  deliberately wrong case midpoint input is 8.929 mW while the fields
  carry 17.844 mW.
* With a fixed applied field of 42 V/m, the larger one-sided residual
  stays above 21 V/m at the first drive edge. It is 25.24 V/m on the
  single-span 4× mesh and 21.01 V/m on the distributed 4× mesh, even
  though the latter has only 0.156 µW of net imbalance.
* At 3×, identical meshes with distributed and narrowed drives give
  respectively −0.331 and −0.332 µW globally. Yet the passive cylinder
  emits +177 and +577 µW. Narrowing triples the peak lower bound to
  63 V/m. Global balance alone obscures a large difference at the wire.

## Additional bound for equal radii

This extension followed the blind prediction. It applies to arbitrary
finite paths with integrable axial currents, a **common radius** $a$ and
the **exact ordinary** softened dyadic in homogeneous lossless free
space. Exclude KH substitutions, extended kernels, images and truncation
of the field integrals. Let $b=ka$, let $\mathbf t$ be the local wire
tangent and define

$$
\begin{aligned}
 \mathbf F(\mathbf v)&=\sum_j\int I_j(s)\mathbf t_j
            e^{ik\mathbf v\cdot\mathbf r_j(s)}\,ds,\\
 Q(\mathbf v)&=|\mathbf F|^2-|\mathbf v\cdot\mathbf F|^2,\\
 D&=\frac{\eta k^2 b^2}{48\pi}\,\mathbb E_{\rm ball}Q(\mathbf v).
\end{aligned}
$$

The average uses the **volume** of the three-dimensional unit ball.
There $0\le Q\le |\mathbf F|^2\le(\int |I|\,ds)^2$ by Cauchy–Schwarz
and the triangle inequality. This also gives an upper bound on $D$.
For $0<b\le\sqrt{8}$ the shortfall is nonnegative and satisfies

$$
 (1-b^2/8)D\ \le\ P_\infty-P_T\ \le\ D .
$$

**Derivation.** Set $\mathbf d=k(\mathbf r-\mathbf r')$. Equal radii
make the field kernel symmetric under exchange of the two elements. As
for the straight wire, only its real part contributes. The power kernel
is $\eta k^2/(8\pi)$ times the operator
$\mathbf 1+\nabla_{\mathbf d}\nabla_{\mathbf d}$ acting on
$\operatorname{sinc}(\sqrt{|\mathbf d|^2+b^2})$. At $b=0$ this gives far
power by the spherical mean argument. To take the difference without
approximating the singular near field, use

$$
 -\partial_q\operatorname{sinc}(\sqrt{|\mathbf d|^2+q})
   =\tfrac16\mathbb E\left[
       e^{i\mathbf v\cdot\mathbf d}\cos(\sqrt q\,w_1)\right].
$$

Here $(\mathbf v,w_1,w_2)$ is uniform on the unit sphere in five dimensions.
Indeed, writing $(w_1,w_2)=\sqrt{1-|\mathbf v|^2}(\cos\phi,\sin\phi)$
gives surface element $d^3v\,d\phi$. Thus $\mathbf v$ is uniform in the
ball and each coordinate has density $3(1-t^2)/4$ on $[-1,1]$. Symmetry
lets us replace the cosine by a complex exponential in that expectation.
Rotate to one axis and integrate this density at
$y=\sqrt{|\mathbf d|^2+q}$. The result is $3(\sin y-y\cos y)/y^3$,
six times the displayed derivative with the indicated minus sign.

The dyadic operator now acts as $\mathbf 1-\mathbf v\mathbf v^T$, yielding
$Q$ in the current integral. Integrate $q$ from 0 to $b^2$. For each
$\mathbf v$, the average cosine over $q$ and $\phi$ lies between
$1-b^2(1-|\mathbf v|^2)/8$ and 1 by $\cos x\ge1-x^2/2$. This proves the
bounds. The relative size can still depend strongly on cancellations in
far power. These estimates do not bound the difference between a filament
solution and a physical finite-radius antenna.

## Numerical controls and replay

[The code](theory.py) keeps each solved current fixed. It uses the
[independent electric integral](thin_wire.py) along the segments and
integrates the Fourier moments of all three current terms analytically.
It uses the [profile](../../../antsolve/kernels/profile.py) values of $k$
and $\eta$ throughout, rescaling the independent electric integral for
consistency. Far powers differ from the [legacy projection](evidence/drive.csv)
by less than $4\times10^{-10}$ relatively on matching runs. For the
dipole, integrate $H_\phi=-\int I\,\partial_\rho G\,ds$ directly at radius
$a$. Close the cylinder with two strips of length $a$ beyond the tips and
two disks. This integration surface avoids the filament endpoints.

The two orders, 16 and 32, apply to Gauss–Legendre quadrature along the
wire, through the unit ball in radius, in $\cos\theta$ and over the end
surfaces. Use twice as many equally spaced azimuths and hyperbolic-sine
coordinates to resolve distances near a wire radius. The signed variation
totals shifted by less than $2\times10^{-14}$ W. The operator differences
lie inside the spectral intervals on all cases except the doublet family.
There the interval widths are below $2\times10^{-21}$ W, far narrower
than the numerical resolution. At order 32 the direct estimates miss the
intervals by at most $2.5\times10^{-15}$ W versus an order change up to
$4.3\times10^{-15}$ W. These comparisons probe integration accuracy only.

From the repository root, the four [tests](../../../tests/test_mesh_theory.py)
and the study require NumPy and CPU PyTorch.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_mesh_theory
.venv/bin/python -m compatibility.validation.mesh.theory /tmp/mesh-theory
```
