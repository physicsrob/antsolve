# A wire whose jacket touches a lossy half-space

We solve the charge problem around the **whole circumference** of a
horizontal, infinitely long coated wire at each axial spatial frequency.
We insert its change to the static potential into a finite, radiating
wire calculation. This separates two length scales. The jacket thickness
is a fraction of a millimetre and each arm is about ten metres long.

Use peak phasors with $\exp(+j\omega t)$, $k=6.283185308(7.2/299.8)$
rad/m and $\eta=376.73$ Ω. In the package's convention the soil has
$e_s=\epsilon_r-j59.96(299.8/7.2)\sigma$. A PEC tube of radius $a$
has air inside. A concentric nonmagnetic jacket extends to $b$ with
complex permittivity $e$. Its centre is $H\ge b$ above the plane.
The region outside the coating and above the soil is air. At $H=b$
the outer dielectric touches the plane and **there is no path for
conduction from the metal to soil**. Water bridges, finite patches of
contact, air pockets, partial burial and exposed tips would require a
different cross section.

## One transverse section

Use a Fourier component of free line charge of wavenumber $p>0$.
In each uniform region the potential satisfies
$(\nabla_\perp^2-p^2)\Phi=0$. Normalize the potential per charge by
$2\pi\epsilon_0$. Write $x=pa$, $y=pb$, $z=2pH$ and
$\gamma=(e_s-1)/(e_s+1)$. Only cosines are needed because each
radial self problem is symmetric about the vertical through its wire.
Measure angle from the ray toward the mirror. For degree $n$, put

$$
A_n(t)=t I'_n(t)/I_n(t),\qquad B_n(t)=t K'_n(t)/K_n(t),\qquad
F_n=I_n(x)/I_n(y),\qquad G_n=K_n(y)/K_n(x).
$$

The [solver](section.py) uses logarithmic ratios with forward recurrence
for $K$, backward recurrence for $I_{n+1}/I_n$ and the Wronskian for
$I_nK_n=1/(A_n-B_n)$. Inside the bore the potential is proportional to
$I_n(pr)$. In the jacket use $u K_n(pr)/K_n(x)+v I_n(pr)/I_n(y)$.
The zero-degree free charge imposes

$$
A_0(x)(u+F_0v)-e[B_0(x)u+A_0(x)F_0v]=1.
$$

For $n>0$ require $u+F_nv=0$. The metal can redistribute its charge
around a section. The longitudinal voltage of the section is determined
by the axial problem. At the jacket's outside let $c$ and $d$ be
outgoing and regular incident potentials at $b$. Continuity gives

$$
G_nu+v=c+d,\qquad
e[B_n(y)G_nu+A_n(y)v]=B_n(y)c+A_n(y)d.
$$

Reflection of an air potential is a mirror of amplitude $-\gamma$.
The modified Bessel addition theorem gives the following translation
from each mirrored outgoing wave into all incident waves at $b$,

$$
d_n=-\gamma\sum_{m=0}^{M}
\frac{2-\delta_{n0}}2
\frac{I_n(y)}{K_m(y)}
[K_{n+m}(z)+K_{|n-m|}(z)]c_m.
$$

Eliminate $u,v$, solve for $c$ and recover the normalized metal
potential $P(p)=u_0+F_0v_0$. Even at tangency every metal point is
separated from the plane. The finite dielectric contrast and finite
angular truncation still matter.

### How to falsify the section calculation

* In homogeneous air outside, recover the
  [isolated annulus](../../../experiments/physics/jacket/annulus.py)
  at all tested frequencies. With $e=1$ and $M=0$ recover the uniform
  ring result $I_0(x)K_0(x)-\gamma I_0(x)^2 K_0(z)$.
* For $\gamma\to1$, $p\to0$, recover $\operatorname{acosh}(H/a)$
  for bare metal. With a coating and positive clearance, compare with
  the [static differential pair](../../../experiments/physics/jacket/pair.py)
  whose identical jackets have centre separation $2H$.
* [Solve again with two equivalent charge layers](controls.py).
  Put unknown single-layer densities on both circular boundaries.
  Match the metal potential, mean free charge and outer displacement.
  Compute the mirror field and its normal derivative **at angular
  samples** using the distance to each image axis. Project those
  samples by cosine quadrature. This exercises a different linear
  system and bypasses the translation matrix above.
* Evaluate the loss independently of the imaginary part of $P$.
  Green's identity gives the jacket energy $U_j$ by the difference
  of outer and inner potential times outward radial derivative,
  averaged around each circle. In soil Fourier transform the interface
  field in the transverse horizontal coordinate with frequency
  $p\sinh t$. The vertical decay is $p\cosh t$. The field energy
  integral in the whole lower half-plane becomes

$$
U_s=\frac{|1-\gamma|^2}{2}\int_0^\infty
\left|\sum_{m=0}^M \frac{c_m}{K_m(y)}
 e^{-pH\cosh t}\cosh(mt)\right|^2 dt.
$$

  Check $\Im P=-\Im(e_s)U_s-\Im(e)U_j$ also for lossy jackets.
  The cross-sectional integrals include the axial electric field
  from the same Fourier mode.

## From the infinite section to a finite radial

Use linear axial currents and constant charge on each interval,
with $q=-I'/(j\omega)$. The free-space static scalar kernel for two
points on the same arm is averaged around both rings. Its axial
Fourier transform is $2I_0(x)K_0(x)$. The static image term of a
horizontal line has transform $-2\gamma K_0(z)$. Replace the two by
$2P$ by adding **only** the transform of their difference

$$
2D(x)=2[P-I_0(x)K_0(x)+\gamma K_0(z)].
$$

Retaining dependence on $p$ matters. The local long-wave correction
to the [isolated jacket](../../../experiments/physics/jacket/README.md)
can make the energy of a short pulse negative. The projection test
uses one such pulse of length $0.1a$. A second test independently
averages the direct and image ring distances over two angles.

To project between intervals use $\delta=D(10^{-8})$ and approximate
$g(x)=[D(x)-\delta/(1+x^2)]/x^2$ by Legendre polynomials on successive
factors of two from $2^{-20}$ to $2^{14}$. Above $x=64$ use the
isolated annulus. The metal-to-plane distance there is many inverse
wavenumbers for these specimens. For edge separation $a t$, form

$$
F(t)=\int g(x)\cos(tx)\,dx-\frac{\pi\delta}{2}e^{-|t|}.
$$

On a panel with midpoint $m$ and half-width $d$ the integral of
Legendre order $n$ is $2d\,j_n(td)\Re[i^n e^{itm}]$, with spherical
Bessel $j_n$. Use those real moments on the complex coefficients.
The correction between cells is $2a/\pi$ times the mixed edge
difference of $F$ plus $2\delta$ times overlap length. Only charge
is corrected. Neither the open end nor the bond to the hub has the
end fringing of a terminated jacket. Distinct radials interact through
their axial charges. This omits the polarization of one coating by
the fields from other arms. An isolated annulus control for elevated
wires sets $\gamma=0$ only in the calculation of $D$. It keeps the
full line image in the axial problem.

## Dynamic wire calculation

The [axial operator](axial.py) uses the mixed potential reaction
$\eta(ik V+S/(ik))/(4\pi)$. $V$ tests current times tangent
dot product and $S$ tests the two current derivatives. Use
$\exp(-ikR)/R$ on the axes except for the static radius terms.
The scaled PEC mirror multiplies scalar interactions by $-\gamma$,
vertical vector interactions by $\gamma$ and horizontal ones by
$-\gamma$. These signs use the outgoing current direction from the
hub on every arm. End terms at the hub cancel by Kirchhoff's law.

The vertical static charge and its image use rings of radius $a_v$,
including when tested against a radial line. At horizontal radius $r$
and vertical separation $z$, define $d=\sqrt{z^2+(r+a_v)^2}$. The
mean over one ring of inverse distance is
$2\mathbf K(4ra_v/d^2)/(\pi d)$, with $\mathbf K$ the complete
elliptic integral of the first kind in parameter convention. The
spoke at the hub has zero charge and can be excluded from this
average. Mixing ring self terms with a line in that cross term
gave a spurious negative work eigenvalue of about $-0.029$ Ω in
the six inch air control. The [test](test_axial.py) checks the
elliptic form against a direct angle average.

Integrate the static kernels on one straight branch with primitives
of $(s^2+d^2)^{-1/2}$, where $s$ is a sum or difference of axial
positions. For self rings $d=2a\sin(\theta/2)$. The analytic means
of $\log d$ and $d^2\log(d/a)$ remove the angular logarithm.
Two primitives suffice for constant charges. Four are needed
for linear currents, including end traces at the hub. The imaginary
part of the direct potential is a smooth sinc and uses Gauss
projection to avoid precision loss from differencing. Distinct
branches use product Gauss rules.

The rest of the reflected field comes from the
[image-subtracted Sommerfeld dyad](../../../experiments/physics/earth/derivation.md).
For vertical self interactions integrate the exact Laplace transforms
of the trial currents on the propagating and evanescent spectra.
The other components use fifth-degree splines of range times the
dyad, in log range and angle. The ordinary grid has 115 ranges and
17 angles. The refined grid has 205 and 29, larger spectral cutoff
and integration orders, and denser one-dimensional range splines.
[Tests](test_axial.py) compare to a deformed Hankel contour. A second
[control](controls.py) evaluates a prescribed 25 mm horizontal
triangular current at nominal tangent centre height by the full
plane-wave dyad without image removal.

### Hub and feed assumptions

The [finite model](model.py) uses exact rotational symmetry. If
$I_v$ is upward current and $I_r$ outward current on each of $N$
radials, enforce $I_v(0)+N I_r(0)=0$. Represent the short section
inside radius 50 mm by straight spokes carrying constant current.
This avoids overlapping insulated charge supports. The same radial
length includes the spoke. A radial ends in an open tip and a
vertical arm ends in an open top. Drive the first 100 mm of the
vertical by a 1 V peak uniform rise and read the mean current there.
The total vertical length includes this interval. Pairs of distinct
radials enter at every azimuthal separation with their multiplicity.
Only the common current mode is solved. A three-dimensional base
plate, the exposed connection to each core, the choke and a cable
would break these approximations.

The copper control adds the internal impedance per length
$\alpha I_0(\alpha a)/(2\pi a\sigma I_1(\alpha a))$ for
$\alpha=\sqrt{ik\eta\sigma}$ and $\sigma=58$ MS/m on the coated
run. This neglects redistribution of magnetic current by neighbouring
conductors. The other controls have perfect metal.

## Energy through the interface

Check against the solved currents, independently of the driving work
and the assembled matrix. Use sky radiation plus the transmitted
Poynting flux through the whole plane. For waves propagating in air,
integrate the outgoing TE and TM amplitudes and the incident amplitudes
weighted by $1-|r_{s,p}|^2$. For [one elevated case](controls.py)
also integrate the transmitted flux from waves evanescent in air
directly, using the exact piecewise linear current transforms.

At tangency, high transverse frequencies extend over many thousands
of cycles of the axial transform. [The power check](power.py) separates
a static term to make this integration tractable. Write $x\ge0$ for the
air decay constant in units of $k$, $u=\sqrt{1+x^2}$ for the horizontal
wavenumber in the same units, $\mu=-ix$ and
$v=\sqrt{e_s-u^2}$ with negative imaginary part. Let $L(u)$ and
$T(u)$ be the longitudinal and transverse projections in the horizontal
plane of the radial current transform in one azimuth. Let $V(x)$ be
the Laplace transform of vertical current measured from the hub. Remove
the common height factor from all three. The incident TM amplitude is
$M=ixL(u)-uV(x)$. Define $M_0=ixL(x)-xV(x)$, the static charge
transform divided by $k$ up to sign. Kirchhoff's law cancels its hub
traces. The two power transmission coefficients are

$$
A_s=\frac{\Re v}{x}\left|\frac{2\mu}{\mu+v}\right|^2,\qquad
A_p=x\Re(e_s/v)\left|\frac{2v}{e_s\mu+v}\right|^2.
$$

Integrate the azimuthal mean of the following quantity in $x$,

$$
\frac{\eta k^2}{16\pi} e^{-2kxH}
\left[A_s |T|^2+A_p |M|^2 + 2\Im\gamma |M_0|^2\right].
$$

The last term subtracts the limiting TM power since
$A_p\to-2\Im\gamma$. Restore the corresponding static energy in the
actual model. For each radial on its own with lossless insulation
this gives

$$
\frac{\eta}{8\pi k}\frac{2}{\pi}
\int_0^\infty [-\Im(e_s)]U_s(pa)
  \frac{|\widehat{I'}(p)|^2+|\widehat{I'}(-p)|^2}{2}\,dp.
$$

Use the transmitted field $U_s$ above with 48 or 64 angular modes.
Unlike the reaction projection, sample the squared axial transforms
directly. Blend Gauss panels into a midpoint rule with step 2
in $p L$ between 40 and 80, with $L$ the full radial length.
Stop at $pa=12$. The refined rule halves this step and ends at
$pa=16$. Short axial waves cannot cross a thick lossless jacket
efficiently. This cutoff would be unsuitable for a lossy jacket.

For the vertical self term and all distinct-wire terms restore
$-\eta\Im\gamma/(8\pi k)$ times the double integral of the two
current derivatives against the static image potential, conjugating
the first derivative. Integrate the constant charges on perpendicular
segments by exact rectangular primitives. For the vertical ring image
use a direct midpoint average over azimuth. For a radial charge at
radius $r$ and angle $t$ around the image ring, the corresponding
rectangle uses horizontal coordinate $r-a_v\cos t$ and perpendicular
offset $a_v|\sin t|$. This checks the sign,
normalization and bookkeeping of the finite solve, including the
junction, within the same approximations. Agreement does not test
the physical accuracy of continuing a uniform jacket past the last
metal section, ignoring the base plate, or replacing transverse
dynamic fields by their static limit.
