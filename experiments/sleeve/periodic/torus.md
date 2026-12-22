# An independent Maxwell calculation on a circular loop

Drive every latitude of a round, hollow metal torus with the same
1 V peak rise around a complete turn. A continuous dielectric jacket
covers the metal. This source is useful because all currents run in
the azimuthal direction around the loop. Rotation leaves the excitation
and fields unchanged. Both free and bound charge vanish. This isolates
the jacket's response to the vector potential, including its own
radiation, without ends or a localized feed.

[The meridian calculation](torus.py) uses the scalar equation for the
azimuthal electric field. It has its own Green function, drive, current
recovery and power integration. [The routed calculation](circle.py)
uses the same physical source on four quarter-turn panels in
$xy$ with the same metal radius, sleeve radius and relative permittivity.
Compare the [results](README.md) for the two methods.

## A scalar transmission problem

Normalize cylindrical coordinates $(\rho,\phi,z)$ by the major radius
$R$ and write $\kappa=k_0 R$, $u=R\rho E_\phi$. The two cross-section
circles of radii $a/R$ and $b/R$ have centre $(1,0)$ in the meridian
plane. For $e^{j\omega t}$ fields and equal permeabilities,

$$
\nabla\cdot(\rho^{-1}\nabla u)+\kappa^2\epsilon_r u/\rho=0.
$$

Here $\nabla$ uses the two meridian coordinates. Impose
$u=-1/(2\pi)$ on both sides of the metal, so the impressed field
opposes the same voltage rise on every latitude. Match $u$ and
$\partial_n u$ at the outer circle with $n$ pointing away from the
cross-section centre. Take $\epsilon_r=1$ in the bore and exterior.

Represent $u$ in each region by single layers on its bounding circles.
Use an independent pair of densities in the dielectric. For a source
with coordinates $\rho',z'$ the kernel per unit meridian arclength is

$$
G=\frac{\rho\rho'}{4\pi}\int_0^{2\pi}
     \cos\phi\, \frac{e^{-j\kappa\sqrt{\epsilon_r} D}}{D}\,d\phi,\qquad
D^2=(\rho-\rho')^2+(z-z')^2+2\rho\rho'(1-\cos\phi).
$$

The cosine projects the current on each source ring onto the target
azimuth. The single layer is continuous. Its normal derivative on the
source circle is the mean derivative plus $\rho\sigma/2$ on the inside
and minus $\rho\sigma/2$ on the outside for density $\sigma$.
The jump follows by integrating the scalar equation with a negative
unit sheet source across the circle.

## Integrate a pair of rings

Set $d=D^2(0)$, $t=D^2(\pi)$ and
$I_n=\frac14\int D^{n-1}\,d\phi$. In the power series of the outgoing
exponential each term multiplies
$[(t+d)I_n-2I_{n+2}]/(4\pi)$. The first three integrals are
$K(1-d/t)/\sqrt{t}$, $\pi/2$ and $\sqrt{t}E(1-d/t)$, using the
complete elliptic integrals in parameter convention. Integrating
the derivative of $\sin\phi\,D^{n-1}$ over the circle gives

$$
(n+1) I_{n+2}=n(t+d)I_n-(n-1)td I_{n-2}.
$$

Differentiate these expressions in the target normal direction too.
At contact the logarithmic singularity stays in the first term. Resolve
it with a sixth-power change of the meridian angle difference up to
$\pi/8$. Use ordinary Gauss quadrature from there to $\pi$. Use both
signs of the angle difference. The largest allowed absolute phase is 4,
so the degree-36 series has exponential remainder at most
$e^4 4^{37}/37!$. [Direct azimuthal sums](test_torus.py) check the
kernel and derivative for separated rings.

Use cosine modes 0 through $m$ for each meridian density. Reflection in
$z$ removes the sines. Project the target values using a uniform
$4(m+1)$-point grid. The field is continuous across the air interface
when the jacket material is set to air. Moving that interface is a
separate check of the derivative jumps.

## Current and power

Define $h=\partial_n u/(j\eta_0\kappa\rho)$. This is $R$ times the
azimuthal component of $n\times H$. Integrate $h_\mathrm{outside} -
h_\mathrm{inside}$ along the inner circle to obtain feed current.
On the outer circle the outgoing power is
$-\pi\int \Re(u h^*)\,ds$. Subtract this from half the real part of
feed current to obtain dielectric heat.

Independently integrate radiation from the exterior density. For
observation polar cosine $\mu$, the electric far field coefficient is

$$
F_\phi(\mu)=\frac{j}{2}\int \sigma \rho
 J_1\big(\kappa\rho\sqrt{1-\mu^2}\big)e^{j\kappa z\mu}\,ds .
$$

Use 16-point Gauss integration of
$\pi\int_{-1}^1 |F_\phi|^2 d\mu/\eta_0$. This checks outgoing power
without evaluating a derivative at the dielectric boundary.

At the smallest and largest radii [the heat test](test_torus.py)
evaluates both single layers throughout the plastic. In polar meridian
coordinates $(r,\theta)$, the independent dissipated power is

$$
P_\mathrm{loss}=-\frac{\pi\kappa\,\Im\epsilon_r}{\eta_0}
\int_{a/R}^{b/R}\int_0^{2\pi}\frac{|u|^2}{\rho}\,r\,d\theta\,dr.
$$

Gauss integration at 16 stations in log radius agrees with the
power difference to within two parts per million.
