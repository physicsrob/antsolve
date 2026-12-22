# The local PEC test on a straight part of a round conductor

A smooth perfect conductor requires zero tangential electric field
where there is no impressed source. This study uses a constant-radius
part of each feeder leg, in free space, away from turns, driven
panels and open ends. There is no physical edge at a panel join.
A nonzero computed field here measures how well the discrete current
enforces the condition.

## What jumps

Use peak phasors with $e^{j\omega t}$. On a cylinder of radius $a$,
write the surface current and its scaled divergence in global axes as

$$
J_s = \frac{I\hat z+H\hat\phi}{2\pi a},\qquad
q = \frac{2\pi a}{k}\nabla_s\!\cdot J_s
  = \frac{\partial_z I+a^{-1}\partial_\phi H}{k}.
$$

Here $H$ is the hoop **current coefficient** called $aH$ in
[the tube basis](../../../antsolve/solvers/joint/round.py).
Each quantity is expanded in $1,\cos m\phi,\sin m\phi$.
The implementation maps the original coefficients with
*round.triplets* and accounts for the reversed path on one leg.

* $I$ is continuous and piecewise linear with an extra quadratic
  bubble in its angular mean.
* $H$ is constant in $z$ on each panel. Its angular variation
  recovers the chosen nonconstant harmonics of $q$.
* $q$ is affine in $z$ in the angular mean and constant along
  each panel for all other harmonics. Both parts can jump at a cut.
  The physical charge density is $j q/(2\pi a c)$ by continuity.

The current has no delta-function divergence at the cut because
the **normal to the cut within the sheet** is axial and $I$ is
continuous. The jump in $q$ itself is enough to generate a logarithm
in the discrete field.

## Two traces from one scalar kernel

Put $C=-j\eta/(4\pi)$, $g=e^{-jkR}/R$. The electric field is

$$
E=C\left[k\int J_s g\,dS+
\nabla\int\frac{\nabla_s\!\cdot J_s}{k}g\,dS\right].
$$

For an observation at height $h$ radially outside the sheet, let
$x=z'-z$ with $z'$ the source coordinate. Define

$$
G_m(x,h)=\frac{1}{\pi}\int_0^\pi \cos(m\theta)
\frac{e^{-jkR}}{R}\,d\theta,\qquad
R^2=x^2+h^2+4a(a+h)\sin^2(\theta/2).
$$

A convolution with $G_m$ acts on each real Fourier phase, and
$K_m=(G_{|m-1|}+G_{m+1})/2$ includes the dot product of the two
hoop directions. The exact straight-part contributions obey

$$
\begin{aligned}
E_{z,m}/C
 &= \int (k I_m+q'_{m,\mathrm{panel}})G_m\,dz'
  +\sum_c [q_m]_c G_m(z_c-z,h),\\
E_{\phi,m}/C
 &= k\int H_m K_m\,dz'
  +\frac{1}{a+h}\int(\partial_\phi q)_m G_m\,dz'.
\end{aligned}
$$

In the first line use $\partial_z g=-\partial_{z'}g$ and integrate
by parts. Each ring contributes $[q]_c=q(z_c^+)-q(z_c^-)$, taking
zero outside the selected straight part at its two extremities.
The second line differentiates around a periodic circle, where
there is no endpoint term. Add the fields from the rest of the
assembly using [the ordinary exterior integral](../../../antsolve/solvers/joint/_round_fields.cpp)
on its own source panels, retaining all original endpoint currents.
Those panels stay a finite distance from the observed locations.

## Limit near a cut

Write $r=\sqrt{x^2+h^2}$. The static $m=0$ ring is

$$
G_0^{\rm stat}=\frac{2 K(\kappa)}{\pi D},
\qquad D^2=r^2+4a(a+h),\qquad
\kappa=2\sqrt{a(a+h)}/D.
$$

The complete elliptic integral $K$ has leading term
$\log(4D/r)$ by [NIST DLMF 19.12.1](https://dlmf.nist.gov/19.12#E1).
For $m>0$ subtract successive cosines before taking $r\to0$.
The identity $\cos(m\theta)-\cos((m-1)\theta)=
-2\sin((2m-1)\theta/2)\sin(\theta/2)$ cancels the angular pole.
Thus, with $b=2a\sin(\theta/2)$,

$$
G_m=\frac{\log(8a/r)}{\pi a}
-\frac{2}{\pi a}\sum_{n=1}^m\frac1{2n-1}
+\frac1\pi\int_0^\pi
\cos(m\theta)\frac{e^{-jkb}-1}{b}\,d\theta +o(1).
$$

All panel integrals of $G_m$ are continuous through the cut because
the logarithm is integrable. Consequently

$$
E_z=A(\phi)\log(8a/r)+B(\phi)+o(1),
\quad A=\frac{C}{\pi a}[q]_c,\qquad
E_\phi=E_{\phi,c}+o(1).
$$

The finite part $B$ includes every other ring, all smooth terms
and the two finite terms of $G_m$ above. At an angle with $A\ne0$
the discrete axial trace has **no finite point value at the cut**.
A radial extrapolation there cannot converge to a finite answer.
Changing the length inside the logarithm would shift $B$ by a constant
times $A$ while leaving the field unchanged. We use $8a$ throughout.
At fixed nonzero $x$ the limit as $h\to0$ exists. A finite probe
distance and a seam value are different observables.

The hoop field can be continuous with an unbounded slope. A
[prescribed step](test_trace.py) in the $\sin 2\phi$ charge coefficient
has $A=A_2\sin 2\phi$. Integrating its static ring term once, at signed
axial offset $at$ from the cut, gives the leading hoop change

$$
2t A_2\cos(2\phi)\,[\log(8/|t|)+1-8/3].
$$

An initial check expected the relative change at $|t|=10^{-7}$ to be
below $3\times10^{-6}$. It was $3.357\times10^{-6}$, relative to the
largest sampled $|A|$. The formula explains that difference. The test
now checks its signed coefficient on both sides at that distance,
then the original convergence criterion at $|t|=10^{-8}$.

## Computing the field

[The modal evaluator](modal.py) first integrates in $z'$ exactly for
each term of the expansion of $e^{-jkR}$. It uses 28 terms with
$kR\le3$ here. Taylor's theorem bounds the pointwise error in the
exponential by $3^{28}/28!$. No expansion in wire radius or panel
length is required. For $b_h^2=R^2-x^2$, use

$$
S_0=\operatorname{asinh}(x/b_h),\quad S_1=x,\qquad
S_{n+2}=\frac{x R^{n+1}+(n+1)b_h^2 S_n}{n+2}.
$$

The primitives of $R^{n-1}$ times $1,x,x^2$ are $S_n$,
$R^{n+1}/(n+1)$ and $S_{n+2}-b_h^2 S_n$. A sixth-power angular
map resolves the integrated logarithm. Ring terms use a separate
hyperbolic sine map at angular scale $r/\sqrt{a(a+h)}$.
The [trace evaluator](trace.py) uses the finite-part expression
at an exact cut only when explicitly requested. Its default is
to reject a query there.

## Computing the surface RMS

With constant radius, equal weights per unit area are uniform in
$z$ and $\phi$. The two component RMS values are the square roots
of the averages of the squared complex magnitudes. Their squares
add for the tangential field.

On each side of each cut, let $d$ be the distance into the panel
and $D$ half its length. The [primary rule](integrate.py) splits
$0<d<D$ at $a$. For the inner interval subtract
$|A\log(8a/d)+B|^2$ from $|E_z|^2$ and add its exact integral

$$
a\big[|A|^2 + |B+(1+\log 8)A|^2\big].
$$

This follows from the first two moments of $\log(a/d)$, 1 and 2.
Integrate the remainder at $d=at^2$ and the next interval at
$d=a\,32^t$ for $0<t<1$. From $32a$ to $D$ use equal subintervals
of at most 150 mm with linear maps. Each interval uses twelve
Gauss points. A single logarithmic tail was sensitive to the order
near the neighboring support. With the extra split the positive
leg of the upper span gives 6.0907 mV/m for the coarse axial
residual at orders 8, 12 and 16.

A second rule integrates the original squared field directly on
$d=Dt^3$ with 64 Gauss points per half-panel. The two rules share
the trace evaluator. Ordinary off-sheet values provide a separate
check of the field calculation. To isolate angular sampling, take
the average of two six-angle mean squares shifted by 30 degrees.
Compare the independent axial rules on the same first six angles.

## Two inexpensive predictions

Both predictions use only the solved basis coefficients, lengths
and radius. Neither evaluates the exterior field or solves a second
linear system.

**Axial.** For each cut use the entire static ring shape
$P_m(t)=\pi a G_m^{\rm stat}(at,0)$. This includes its logarithmic
asymptote. Tabulate $W_m=\int_0^\infty |P_m(t)|^2dt$ once.
For panel length $\ell$ predict

$$
\widehat R_z^2=\frac{a}{\ell}
\sum_{c\text{ at either end}}\sum_{m=0}^M
W_m\langle|A_{c,m}|^2\rangle_\phi .
$$

This adds the two isolated half-line contributions, discarding
their overlap and all smooth fields. The integral exists because
$P_m=O(\log t)$ at the origin and $O(1/t)$ or smaller at infinity.

**Hoop.** On an infinitely long static cylinder and for $m>0$,

$$
\int_{-\infty}^{\infty}G_m^{\rm stat}(x,0)\,dx = 1/m.
$$

To see this, integrate first over $-L<x<L$ to obtain
$2\operatorname{asinh}(L/b)$. As $L\to\infty$ the angular constant
drops out and the remaining projection is that of
$-2\log(2\sin(\theta/2))$. Its cosine series follows by taking
the real part of $-\log(1-u e^{j\theta})$ as $u\uparrow1$.
The projection here is the angular mean against $\cos m\theta$,
half the usual cosine coefficient.

Let $\mathcal R$ rotate each pair of coefficients
$(q_{\cos},q_{\sin})\mapsto(q_{\sin},-q_{\cos})$ and discard the
angular mean. This is the azimuthal derivative divided by $m$.
The static self field from a slowly varying angular charge is
approximately $(C/a)\mathcal R q$. If the charge is locally linear
and a panel constant represents its center value, the missing
variation gives the residual estimate

$$
\widehat E_\phi(z)=-\frac{C}{a}(z-z_i)\mathcal R
\frac{q_{i+1}-q_{i-1}}{z_{i+1}-z_{i-1}}.
$$

Here $z_i$ are panel centers. The squared RMS of the linear offset
is $\ell^2/12$. No slope is fitted to observed fields. On equal
panels and for equal neighboring jumps, the predicted hoop RMS is
$\pi/\sqrt{12}$ times the angular RMS of the nonzero harmonics of
$A$. The approximation neglects angular charge variation beyond
the represented order, rapid changes along the line, nonlocal
effects and the vector term. These assumptions can fail.

For a fixed gradient, adjacent charge jumps scale as $\ell$. The
model therefore predicts $\widehat R_\phi\propto\ell$ and
$\widehat R_z\propto\sqrt{\ell}$ while panels are long compared
with the wire radius. The latter combines smaller jump amplitudes
with more cuts per metre. This argument stops applying when the
near-cut regions overlap appreciably.

## A check on angular orders the solve left out

Both displayed trace equations preserve each angular order $m$.
In particular, projecting the vector current onto the observer's
hoop direction changes the radial kernel to $K_m$, while preserving
$m$ as a function of the observer angle. On this straight coaxial
part of the model its own contribution contains only orders through
the chosen maximum $M$. Higher orders of the residual are therefore
entirely due to the rest of the assembly.

Evaluate the fields from those remote panels at twelve angles on
one ring at the panel midpoint. Drop the projection onto
$1,\cos m\phi,\sin m\phi$ for $m\le M$ and take the angular RMS of
what remains. The operation has no near-singular integration on
the observed conductor. It measures an unrepresented part of the
field directly. Finite angular sampling can still alias higher
orders. A second estimate uses the two Gauss stations on the panel.

In the angular mean square these components are orthogonal to the
retained orders. Combine their squared residuals with the two
current-only predictions to test whether a few off-leg observations
help identify angular under-resolution. This also tests a deliberate
negative control. With $M=0$, the predicted angular slope vanishes
identically, however strong the transverse field from the other leg.

The log coefficient, the local PEC violation, and these predictions
are different quantities. The first is fixed by the solved basis.
The second requires a field evaluation. The predictors estimate it
under the approximations above, without bounding the error in a
terminal current, gain or impedance.

## A check that samples the full field

The [sparse experiment](sampling.py) evaluates both tangential
components at 2, 4 or 8 open Gauss rings per panel, using twelve
angles on each. The same field evaluation supports both the
angular projection check and direct measurement of the represented
modes. A pair of stations integrates the square of a linear residual
exactly. It misses much of the near-cut axial field.

Correct this by replacing the sampled contribution of each squared
static ring profile with its actual integral. For a normalized Gauss
rule $Q_n$ on $0<u<1$, with $\lambda=\ell/a$, add the following
quantity to the sampled axial mean square.

$$
\sum_{c,m}\langle|A_{c,m}|^2\rangle_\phi
\left[
\lambda^{-1}\int_0^\lambda P_m(t)^2\,dt
 - Q_n\!\left(P_m(\lambda u)^2\right)
\right].
$$

The correction is identical for the two ends by symmetry. Compute
the bracket once per aspect ratio, mode and rule. Subtract the
unused tail from $W_m$ by changing variables to $t=\lambda/u$.
The subtraction avoids counting the ring profile twice.
Only the isolated squared static contributions receive this
correction. Interference with the smooth field, overlap between
cuts and rapid variation due to other bodies still depend on where
the rings land. Comparing different sample counts tests the
sensitivity of that estimate.
