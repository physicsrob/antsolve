# Can Antsolve integrate the reflected field down to the soil?

[Reflected reaction](../../experiments/physics/earth/README.md) ·
[Driven low wire](../../experiments/physics/lowwire/README.md)

**Try the wire matrix first.** A direct Sommerfeld integral could give an
optimizer smooth geometry and frequency derivatives for wires above a
homogeneous, passive, nonmagnetic half-space. The accuracy bar is high.
On [eight horizontal tube cases](../../experiments/solvers/default/README.md#eight-more-predictions)
the existing Antsolve calculation stayed within 0.015% of an independent
impedance estimate. The lowest tube center was 55 radii above ground.
The open question is what happens within a few radii.

## Where the present calculation changes

For GN 2 without explicit KH, [assembly](../../antsolve/solvers/integrals/assembly.py#L132)
blends two answers. The [elevated integral](../../antsolve/solvers/integrals/spectrum.py)
transforms both wires analytically. Its contour needs more nodes as
height falls and can amplify roundoff exponentially with lateral span.
Low or distant pairs use [two displaced rays](../../antsolve/solvers/integrals/soil.py#L99),
SOMNEC interpolation and a Norton approximation. The paired rays resolved
[a derivative that changed with wire order](../../experiments/solvers/robustness/soil-gradients.md).
Interpolation boundaries remain. Keep NEC-2, explicit KH, point fields
and patches unchanged. Buried conductors and electrical contact with
soil require separate models.

## Why one image leaves a long tail

Use the [solver conventions](../../experiments/solvers/default/spectrum.md)
of wavelengths, $K=2\pi$, $e^{+i\omega t}$ and $\operatorname{Im}\epsilon\le0$.
Let $u$ be horizontal wavenumber divided by the air wavenumber,
$\mu=\sqrt{1-u^2}$ and $v=\sqrt{\epsilon-u^2}$ with outgoing, decaying
roots. For horizontal unit direction $e$, set $s=\hat z\times e$ and
$p_\pm=\pm\mu e-u\hat z$. Conjugating [Koh’s equations 1–4](https://ietresearch.onlinelibrary.wiley.com/doi/full/10.1049/mia2.12208)
gives the Fresnel coefficients and image factor for this convention.

$$
D=r_s ss^T+r_p p_+p_-^T,\quad
r_s=\frac{\mu-v}{\mu+v},\quad r_p=\frac{\epsilon\mu-v}{\epsilon\mu+v},
\quad\gamma=\frac{\epsilon-1}{\epsilon+1}.
$$

Extract $\gamma D_{\rm PEC}$ with perfect-conductor coefficients $(-1,1)$.
Evaluate the TM difference without subtracting nearly equal numbers.

$$
r_p-\gamma=\frac{2\epsilon(1-\epsilon)}
{(\epsilon+1)(\mu+v)(\epsilon\mu+v)}.
$$

This falls as $u^{-2}$ while the TM dyad grows as $u^2$. The remaining
electric kernel can approach a constant before height attenuation.

## Proposed second subtraction, unverified

Use the real propagating interval $0\le\mu\le1$ and evanescent
$\mu=-ix$, $x=\sqrt{u^2-1}$. With $a=K(z+z')$, the evanescent measure
and kernel give $i e^{-ax}G\,du$, suppressing the common horizontal phase.
For fixed finite soil permittivity expand

$$
G=\frac{u}{x}(D-\gamma D_{\rm PEC})=G_0+G_2/u^2+O(u^{-4}).
$$

Write $p_+p_-^T=u^2 A+B+O(u^{-2})$ and
$C=\epsilon(\epsilon-1)/(\epsilon+1)^2$. Expanding both roots gives

$$
G_0=\gamma ss^T+C A,\qquad
G_2=\frac{G_0}{2}+\frac{\epsilon-1}{4}ss^T+
C\left[B+\left(\frac{\epsilon+1}{4}+\frac{\epsilon}{\epsilon+1}\right)A\right].
$$

Since $u-x=1/(u+x)$, subtract the following from $e^{-ax}G$ with
the **same horizontal phase** and $h=(1-e^{-u})/u$, taking $h(0)=1$.

$$
S=e^{-au}\left[G_0+\tfrac a2G_0h+
(G_2+\tfrac{a^2}{8}G_0)h^2\right].
$$

Restore its integral over $[0,\infty)$ and deduct the excess over $[0,1]$.
The coefficients contain only angular orders $m=0,1,2$. For horizontal separation $\rho$,
write $b=K\rho$ and $R=\sqrt{a^2+b^2}$. Use

$$
\int_0^\infty e^{-au}J_m(bu)\,du=\frac{1}{R}\left(\frac b{a+R}\right)^m.
$$

Each factor $h=\int_0^1 e^{-tu}dt$ adds one height integration.
The expansion predicts a residual of order $u^{-3}$ or smaller and
first spatial derivatives of order $u^{-2}$ or smaller as clearance
vanishes. Seawater is a severe cancellation test. The expansion needs
$u^2\gg|\epsilon|$, yet the subtraction applies at small $u$ too.
The restored terms remain
singular at $R=0$. The hardest part is reconciling axial moments with
finite circumference. Count the local image and its
[cylinder correction](../../antsolve/solvers/integrals/cylinder.py#L325)
once each. An axial subtraction alone cannot establish accuracy near contact.

## Implementation and rejection tests

Preserve all nine products of $1,\sin(Kt),\cos(Kt)-1$. The height
polynomials require moments through degree two. Combine exponentials at
the endpoints to avoid overflow on tilted wires. Split at the soil
branch point in the lossless limit. For grazing pairs compare angular
Bessel reduction with the existing contour. [Egel et al., section 4](https://www.lti.kit.edu/rd_download/licht2006/Egel_Efficient_Sommerfeld_Integration_revised.pdf#page=3)
discuss contour deformation and branch cuts.

Freeze quadrature decisions while differentiating physical coordinates,
wavelength and permittivity. Pass permittivity explicitly through
[reverse replay](../../antsolve/solvers/integrals/differentiation.py).
The [design API](../../antsolve/solvers/design.py#L107) currently fixes
frequency and builds a table from a scalar.

1. Compare separated interface fields with [Koh’s total fields](https://ietresearch.onlinelibrary.wiley.com/doi/full/10.1049/mia2.12208), including
   the direct wave. Check matched media, low loss, seawater and grazing incidence.
2. Extend the [skew pair](../../tests/test_solver_soil_gradients.py) and
   [independent spatial quadrature](../../tests/test_solver_spectrum.py)
   to coincident horizontal projections. Compare forward and reverse
   derivatives with converged one-sided differences in height, yaw and frequency.
3. Lower the [independent tube](../../experiments/galerkin/earth_reference.md)
   toward one radius. Check source work against upward and transmitted
   flux including evanescent waves. Reject replacement if the existing
   [accuracy budgets](../../experiments/solvers/default/ground-protocol.md)
   fail or slopes drift under refinement.
