# Replication notes

## What is integrated

Use $e^{+i\omega t}$, passive nonmagnetic half-spaces with
$\operatorname{Re}\epsilon\ge1$, $\operatorname{Im}\epsilon\le0$, and
$k=2\pi$ per wavelength. Write $u=k_\rho/k$, $\mu=\sqrt{1-u^2}$,
$v=\sqrt{\epsilon-u^2}$ and choose outgoing or downward-decaying roots.
The [design note](../../../research/physics/sommerfeld.md) defines
$r_s,r_p,\gamma$ and the $G_0,G_2$ expansion. The reflection signs follow
the TE/TM decomposition in [MIT 6.635, equations 1–2](https://ocw.mit.edu/courses/6-635-advanced-electromagnetism-spring-2003/be2e3d960ea741a50e6247c590739de2_Mar03.pdf)
with the phasors conjugated.

Normalize the reflected electric reaction $-E$ per pair of current moments
by $\eta k^2/(4\pi)$, $\eta=376.73$ Ω. Use $a=k(z+z')$, $b=k\rho$ and take $\rho$
from source to receiver. Subtract $\gamma$ times the exact PEC image. With
$s=r_s+\gamma$, $p=r_p-\gamma$, $C_\pm=(J_0\pm J_2)/2$ at argument $bu$, the
azimuthal mean of the residue in the radial frame is

$$
(rr,\phi\phi,zz,rz)=(sC_+-\mu^2 p C_-,\ s C_- - \mu^2 p C_+,\,
u^2 p J_0,\ i\mu u p J_1),\qquad zr=-rz.
$$

Multiply by $e^{-ia\mu}$ and integrate over $0\le \mu\le1$, then over
$\mu=-ix$ with measure $i\,dx$, $0<x<\infty$. The [implementation](kernel.py)
rationalizes the TM difference. Lossless roots use quadratic panels
adjacent to $x=\sqrt{\operatorname{Re}\epsilon-1}$. A small loss rounds the root
over a width of order $|\operatorname{Im}\epsilon|/(2x)$ there. Grading on this
scale matters for $\partial_\epsilon v=1/(2v)$.

## Analytic restoration and the controls

For the second subtraction change the evanescent measure to
$i(u/x)\,du$. Let $R=\sqrt{a^2+b^2}$, $q=b/(a+R)$ and $l=\log(a+R)$.
For $m=0,1,2$ the Laplace transform of $J_m(bu)$ is $F_m=q^m/R$.
Two successive primitives in $a$ are

$$
P=(l,-q,-q^2/2),\qquad
Q=(a l-R,\ b(-l+q^2/2)/2,\ b(q+q^3/3)/4).
$$

With $h=(1-e^{-\delta u})/u$ and $\Delta F(a)=F(a+\delta)-F(a)$, restore the integral
of the [proposed subtraction](../../../research/physics/sommerfeld.md#proposed-second-subtraction-unverified)
from zero to infinity as

$$
G_0 F + (aG_0/2) \Delta P + (G_2+a^2G_0/8)\Delta^2Q .
$$

Deduct the extra interval $0<u<1$ numerically. Differentiate coefficients
and primitives before contraction. The residual decays algebraically even
at $a=0$ for distinct points. This does not remove the $R=0$ singularity.

* The hard-cutoff test uses $\delta=1$, as proposed. The other tests use
  $\delta=\min(1,6/\sqrt{|\epsilon|})$ when applying the subtraction.
* On $U/2<u<U$ multiply the numerical remainder by
  $I_{2-2u/U}(14,14)$, the regularized incomplete beta function. This
  smooth taper is an empirical choice. The short test uses
  $U=\max(32,64/R)$ and the adapted test $U=\max(32,320/R)$.
  The reported adapted result uses the second subtraction only for
  $R\sqrt{|\epsilon|}<6$. These are research controls, with quadrature decisions
  frozen in the derivative. No tolerance guarantee or smooth production
  switch is implied. [Michalski and Mosig](https://www.tandfonline.com/doi/full/10.1080/09205071.2015.1129915)
  describe alternatives for oscillatory tails.
* [The reference](reference.py) bends the low-$x$ path upward to pass
  above the lossless branch and returns it to the axis. For $b\ge a$,
  replace $J_m$ by the mean of the two Hankel functions beyond
  $u_*=\sqrt{\operatorname{Re}\epsilon}+1$. Continue along
  $u=u_*+(1\pm i)t$, using $H^{(1)}$ above and $H^{(2)}$ below.
  The tail decays as $e^{-(a+b)t}$ up to powers. Both rays satisfy
  $\operatorname{Re}(u^2-\epsilon)>0$. For $a>b$ the real tail decays rapidly.
  See [DLMF 10.4](https://dlmf.nist.gov/10.4) and
  [10.17](https://dlmf.nist.gov/10.17) for the identities, and
  [Egel et al., section 4](https://www.lti.kit.edu/rd_download/licht2006/Egel_Efficient_Sommerfeld_Integration_revised.pdf#page=3)
  for contour cautions. The reference uses neither the second subtraction
  nor the taper. We repeated it without any image removal.

For positive-clearance wires the test uses the simpler decay bound
$U=34/\min a$ with both subtractions and no taper. The independent
plane-wave check integrates the full axial transforms from
[the existing spectral calculation](../../solvers/default/spectrum.md)
on separate real intervals. The ring reference extends to
$x=32/[2k(H-r)]$, accounting for growth of the circular average.
Refinement changes each axis independently of the spatial result.

At $a=0$, $b>0$, the direct plus reflected weighted trace
$T=rr+\phi\phi+zz/\epsilon$ has the spectral factor $4/(\mu+v)$ in the $u\,du$ measure.
Indeed $(\mu v+u^2)(\mu+v)=\epsilon\mu+v$. Rationalize $1/(\mu+v)=(v-\mu)/(\epsilon-1)$,
apply the scalar Weyl identity and take two height derivatives. With
$W(t)=(1+it)e^{-it}$ this gives a closed sign and normalization check,

$$
T=4i\,[W(\sqrt{\epsilon}\,b)-W(b)]/[(\epsilon-1)b^3].
$$

The error was below $1.3\times 10^{-10}$ relative across 20 separated interface
points. This combination of components complements the numerical dyad
checks. [Koh](https://doi.org/10.1049/mia2.12208) treats individual
interface fields. No incomplete Hankel functions were required here.

## Horizontal tube correction

Let $Z[I]$ be the axial reflected reaction on the prescribed current.
Let $S[I]$ retain only the static image with coefficient $\gamma$.
The corresponding point kernel along $x$ is
$i\gamma(1-3b^2/R^2)/R^3$ in the same normalization. Integrating the static
potential against $I'$ on each axis has no end terms for this current.
To average the potential about both circles, perform one angular integral
using $2K(m)/(\pi D)$, where $s$ is the transverse distance of the other
point to the image axis, $D^2=(x-x')^2+(s+r)^2$ and $m=4sr/D^2$.
[The remaining quadrature](tube.py) gives $S_{\rm ring}-S$ and the
log-height derivative.

For axial spatial frequency $kq$, the full ring transform contributes
$J_0(kr\sqrt{1-q^2})^2$. The static transform contributes $I_0(krq)^2$.
Expand both through $r^2$ **after** adding the exact static correction.
A factor $(kq)^2$ acting on the current product is the transform product
for $I'$ at both ends of the interaction. The resulting approximation is

$$
Z_{\rm ring}[I] \simeq Z[I]+S_{\rm ring}[I]-S[I]
+\frac{r^2}{2}\left(Z[I']-S[I']-k^2 Z[I]\right).
$$

Here $S[I']$ means the static **field kernel** tested on $I'$, including
its nonzero end traces. The $-k^2$ term multiplies the whole axial
reaction. Omitting the static part of that term degraded the soil result.
The expansion is not uniform in $q$. Extrapolation to contact, radius steps
or other current profiles needs separate evidence.

The [spectral tube check](tube.py) uses the unexpanded transform with a
scaled $I_0$ for imaginary arguments. It evaluates power in the air as in
[the independent tube reference](../../galerkin/earth_reference.md). In
the lower medium let $t_s=2\mu/(\mu+v)$ and $t_p=2v/(\epsilon\mu+v)$ transmit
tangential electric fields. The downward power weight on either real
integration axis is

$$
\sin^2\phi\,\operatorname{Re}v\,|t_s|^2/|\mu|+
\cos^2\phi\,|\mu|^3\operatorname{Re}(\epsilon/v)\,|t_p|^2 .
$$

Multiply by the squared current transform, ring factor and height attenuation.
Average in azimuth and multiply by $\eta k^2/(16\pi)$ for peak-current phasors.
On the real axis this equals the incident-minus-reflected flux. On the
evanescent axis it includes the interference contribution automatically.
