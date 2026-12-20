# Field and port normalization

The [study](README.md) uses two independent scalar fields on an
axisymmetric meridian. [The finite elements](meridian.py) use one upper
half-domain and separate traces wherever a sheet interrupts the air.
The electrodes and excitation are mirror images of opposite voltage.
The coordinate $x=r/a$ is radial and $y=z/a$ is axial. The upper tip
is at $y=250$. Denote the gap width in radii by $d=g/a$ and write
$\kappa=\omega a/c_0$.

## The magnetic field solve

Following the [jacket experiment](../jacket/README.md), set
$h=\eta r H_\phi/(j\kappa V)$ with dimensional $r$ in this definition.
Use the regular solution $h=O(x^2)$ on axis and $\partial_y h=0$ on the
midplane. With $p=\eta I/(2\pi j\kappa V)$, Ampère's law gives

$$
\frac{a\mathbf E}{V}=\frac{1}{\epsilon_r}
\left(-\frac{h_y}{x},\ \frac{h_x}{x}-\frac{2p}{b^2}\mathbf 1_\text{source}\right).
$$

The source indicator is zero for a continuous span. For tests $v$ write

$$
A(v,h)=\int\left(\epsilon_r^{-1}\nabla v\cdot\nabla h-\kappa^2vh\right)
\frac{dx\,dy}{x}.
$$

* **Real gap.** Integrating the source term to the edge of its cross
  section gives $A(v,h)=pD(v)$ with
  $D(v)=(2/b^2)\int_0^{d/2}v(b,y)\,dy$. The work voltage condition is
  $Fp-D(h)=1/2$, where $F=d/b^2$. Solve once for $h/p$ then scale.
  This includes the source field. Removing $F$ loses its direct work.
* **Span.** Use $A(v,h)=D(v)$ with
  $D(v)=d^{-1}\int_0^{d/2}(v_\text{out}-v_\text{in})\,dy$ at $x=1$.
  The sheet current gives $p=2D(h)$. The open control ties both
  traces together at the tip. The capped control separates the
  interior from the exterior across both side and tip.

For either port $c=2\pi p$ and $Y=j\kappa c/\eta$. At zero frequency
$c$ is terminal charge per volt in units of $\epsilon_0 a$, by current
continuity. For the electrostatic energy check, solve an independent
Dirichlet problem for $\phi$ in units of $V$. Set the midplane and
distant boundary to zero and the upper rod to $1/2$. For the span,
use $\phi(1,y)=\min(y/d,1/2)$ on both faces and $1/2$ on the upper tip.
Then $c_\text{energy}=4\pi\int x\epsilon_r|\nabla\phi|^2\,dx\,dy$.
Both calculations include any air inside a driven shell.

## Resolution

Tensor Lagrange elements are cubic in the base run. In the first
radial cell of the magnetic solve, a polynomial vanishing at every
node adjusts the derivative at zero. This keeps $1/x$ integrable.
Use $p_\text{degree}+4$ Gauss samples per coordinate. Cells grow by
a factor 2.5 from the corners with a nominal initial width of $0.001a$.
The static boundary lies a further 44 half-lengths away, or 44 radii
for short disks. At nonzero frequency the real exterior extends
$0.55\lambda$ before a [cylindrical coordinate stretch](https://experts.illinois.edu/en/publications/perfectly-matched-layer-in-cylindrical-coordinates/).
Over the next $0.7\lambda$ subtract $j1.4\lambda t^3$ from each
coordinate, with $t$ the fraction across its own layer. Use 12 cells
across each layer. The outer boundary has zero normal derivative.

The **rim** control reduces the initial width by five and the
**p4** control raises degree by one. The **far** control increases
the outer reach by 40%, including layer thickness, attenuation and
a proportional cell count for radiation problems. Changing the
near-edge grading also changes some coarser cells. The air and collar
in a pair always use the same mesh.

## Independent observations

[Radiation](observables.py) uses the PEC surface current from the two
magnetic traces, the analytic transform of the volume source, and
$j\omega\epsilon_0(\epsilon_r-1)\mathbf E$ in the collar. Transform
axial and radial currents with $J_0$ and $jJ_1$ respectively, then
project transverse to each observation direction. Integrate the
resulting power pattern using 18 polar samples on the hemisphere.
Add heat from $-\omega\epsilon_0\Im(\epsilon_r)\int|\mathbf E|^2\,dV/2$
in the collar. Compare with $\Re Y/2$ for 1 V peak.

The [dielectric response](../../../research/physics/first-experiment.md)
uses the unconjugated field product. For $\chi=\epsilon_r-1$ at zero
contrast the fixed-voltage form of
[Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2)
is $\partial_\chi Y=j\omega\epsilon_0\int \mathbf E\cdot\mathbf E\,dV/V^2$.
For a cube, integrate the angle covered by its transverse square
at each radius, splitting at tangencies, corners and element boundaries.
The translation derivative integrates the two opposing faces directly.
The [independent tube calculation](../cube/README.md) uses the same
physical observations with a spectral field.

To perturb the gap, keep the tips fixed. Move the mesh affinely
on $[0,d/2]$ and $[d/2,2]$ and hold it fixed above that.
The derivative of axial stretch is $1/d$ and $-1/(4-d)$ in the
two moving regions. Multiply each radial stiffness and mass
integrand by this strain and each axial stiffness by its negative.
For a radius-scaled gap derivative at fixed $h,p$, the symmetric
equations give

$$
\partial_d c = -4\pi\big[A'(h,h)-2pD'(h)+p^2F'\big]
$$

for rods. Here $D'=D/d$, $F'=1/b^2$. For a span only $A'$ remains.
The same formula with $A'$ from the collar stiffness and the
other terms zero gives the dielectric derivative. In both cases
transpose symmetry requires **no conjugation**.

## Source-radius reduction

Here is a [source reduction](source.py) for this idealized current.
Write $x=r/a$, $\kappa=ka$, and $d=g/a$. For $0<x<1$ take the
$z$ average of $E_z$ through the gap. Subtract the particular field
$j\omega\mu_0 I e(x)/(2\pi)$ that vanishes at the aperture $x=1$.
The PEC disks admit this $z$-independent field. Its equation is

$$
(x e')'+\kappa^2 x e = 2x\,\mathbf 1_{x<b}/b^2,\qquad e(1)=e'(0)=0.
$$

Multiplying by $J_0(\kappa x)$ and subtracting its homogeneous equation
gives $x J_0^2(e/J_0)'=P(x)$, where
$P(x)=(s/b)^2\,2J_1(\kappa s)/(\kappa s)$ with $s=\min(x,b)$.
The particular field contributes $e'(1)I=T_b I$ to the total aperture
current. The remaining source-free average field varies as
$J_0(\kappa x)$, so its disk-average voltage equals $T_b$ times
the aperture voltage. Integrating the particular field once more gives

$$
T_b=\frac{P(1)}{J_0(\kappa)},\qquad
Z_b^{\rm series}=\frac{j\eta\kappa d}{2\pi}
\int_0^1 \frac{P(x)^2}{xJ_0(\kappa x)^2}\,dx,\qquad
Z(b)=T_b^2 Z_{\rm aperture}+Z_b^{\rm series}.
$$

Here $Z_{\rm aperture}$ is the remaining problem driven by a uniform
axial current sheet at $x=1$, with voltage averaged around that surface
and integrated through the gap. This reduction assumes an empty gap
apart from the prescribed source and frequencies below the first
$J_0$ zero. At small $\kappa$ the integral tends to
$\log(1/b)+1/4$. Changing $b$ scales $\Delta Z$ by the squared ratio
of the two $T_b$ values. The series terms remain in the denominator
of $\Delta Y=-\Delta Z/(Z_{\rm air}Z_{\rm loaded})$.
