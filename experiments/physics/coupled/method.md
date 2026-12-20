# Spectral solution for two open cylindrical sheets

Use the [surface weak form](../../bends/methods.md#surface-equation) with
$e^{j\omega t}$, $k=6.283185308 f/(299.8\times10^6)$ rad/m, peak
phasors and the [straight-tube basis](../../galerkin/reference.md).
The axial coordinate is $t=z/L$ for half-length $L$, $\kappa=kL$,
$r=a/L$ for radius $a$, and $x=D/(2a)>1$ for axis spacing $D$.
Both azimuthal frames have their origin facing the other tube. Rotating the
frame by $\pi$ puts both axial tangents along $+z$. The field on each
active span of width $g$ is $V/g$ along this axis.

## Unknowns and testing

Symmetry about the plane through both axes allows only cosines for axial
current and sines for circumferential current. The axial current crossing
a cut in $d\phi$ is $\sum_{m\ge0}I_m(t)\cos(m\phi)d\phi/(2\pi)$.
Use the independent divergence primitives $D_{m>0}$ in amperes and set
$D_0=I_0$. The hoop coefficient multiplying $\sin(m\phi)$ in A/m is
$(D'_m-I'_m)/(mL)$, so the surface divergence times $2\pi a$ is
$\sum_m D'_m\cos(m\phi)/L$. Primes here denote $t$ derivatives.
The charge integrated from a cut to the positive rim is proportional to
$D_m(t)/(j\omega)$ since $D_m(1)=0$.

For each $I_m$ and $D_m$ use $\cos(n\arcsin t)/n$ for the first $N$
positive odd $n$. This enforces zero current through the open rims while
allowing inverse square-root edge behavior in charge and hoop current.
Its axial Fourier transform is $\pi J_n(q)/q$. The unit drive vector $b$
is the exact average of the mean basis over the active span.

For opposite or equal drives use the self kernel minus or plus the mutual
kernel. Let $C$ and $H$ be the resulting scalar and hoop angular matrices.
With $u$ and $d$ selecting the axial and divergence coefficients for each
axial order, and $v_m=(d_m-u_m)/m$ for $m>0$, the bilinear form between
orders $n,l$ is

$$
\frac{j\eta\pi}{\kappa}\int_0^\infty J_n(q)J_l(q)
\left[\frac{\kappa^2}{q^2} u_n^TCu_l-d_n^TCd_l+
(\kappa r)^2 v_n^THv_l\right]dq.
$$

This gives a complex symmetric matrix $A$. With a real projection $U$
solve $U^TAU c=U^Tb$, write $w=Uc$, and use $Y=b^Tw$. A pair of
unit drives in one symmetry has accepted power $\Re Y$ watts.
[Spatial radiation](pair.py) integrates both current sheets in physical
angles, projects transverse to each ray and integrates the squared
combined field over the sphere.

## Angular kernels

Let $\beta=r\sqrt{q^2-\kappa^2}$ use the positive imaginary root below
the branch point. Write $F_j=I_j(\beta)$ and $G_j=K_j(2x\beta)$ for
modified Bessel functions, extending negative orders by symmetry.
The axial transform of the Green function is
$K_0(\beta R_\perp/a)/(2\pi)$. Apply [Graf's addition theorem](https://dlmf.nist.gov/10.23.E7)
[twice](https://dlmf.nist.gov/10.44.ii) and average over both angles.
For cosines of order $m,p$ the mutual kernel is

$$
C_{mp}=\frac{F_mF_p}{4\pi}(G_{m+p}+G_{m-p}).
$$

For the hoop kernel include the tangent dot product
$-\cos(\phi-\theta)$ and test with sines, giving

$$
H_{mp}=\frac{
 (F_{m+1}F_{p-1}+F_{m-1}F_{p+1})G_{m+p}
 -(F_{m+1}F_{p+1}+F_{m-1}F_{p-1})G_{m-p}}{8\pi}.
$$

Self kernels are diagonal. With $R_j=F_j K_j(\beta)$,
$C_{mm}=(1+\delta_{m0})R_m/(4\pi)$ and
$H_{mm}=(R_{m-1}+R_{m+1})/(8\pi)$ for $m>0$.
Use exponentially scaled functions. The implementation limits the maximum
order to 16 to keep the separate factors representable near the branch
for these cases. It needs no gap-dependent angular quadrature.

## Two transverse shapes

The [differential electrostatic profile](https://arxiv.org/pdf/2305.11827#page=6)
has cosine moments $t_m=\exp(-m\,\operatorname{acosh}x)$. For the common
profile, give the two infinite cylinders equal charges. An additive
reference potential drops out of every positive-order equation.
Expanding the mutual logarithmic potential in $h=1/(2x)$, the self
potential of a profile $1+2\sum_{m>0}t_m\cos m\phi$ contributes $t_m/m$.
The other cylinder adds $h^m/m+\sum_{p>0}K_{mp}t_p$. Equating the
nonconstant part to zero gives

$$
[\operatorname{diag}(1/m)+K]t=-h^m/m,\qquad
K_{mp}=\binom{m+p}{m}\frac{h^{m+p}}{m+p}.
$$

Here $K$ denotes the static interaction matrix. The [tests](test_pair.py)
independently check this system against Kelvin images. These profiles
do not tie together the two conductors' currents.

In the tables, M followed by a number keeps all free cosines through
that order. The dual space keeps the mean and both positive-order
columns. The cos+diff and cos+dual spaces keep a free first cosine and
start the indicated columns at $m=2$. Orthogonalize the common column
against the differential column and normalize it, especially at wider
spacing. Apply the same projection to both $I$ and $D$. The hoop
primitive above follows automatically.

At fixed voltage profile the spacing derivative of $Y$ is
$-w^TA_xw+2(U_xc)^T(b-Aw)$. Differentiate the Bessel factors, both
transverse profiles and the orthogonalization. Omitting $U_x$ changes the
common admittance slope by 1.62% for cos+diff at $x=1.1$. For high
axial counts, project each angular matrix before integration, including
both moving-column terms. The tests compare both paths and check live
centered differences.

## Drive width

For a 1 V and −1 V pair use the ideal TEM telegrapher equations with
differential voltage forcing $2/g$ over the active span,
$I''(z)+k^2 I(z)=-2jk/(g Z_0)$ there and zero forcing elsewhere.
Use $I'(0)=I(L)=0$ on a half-line and match $I,I'$ at $g/2$.
Averaging the current on the drive gives, for $v=kg/2$ and
$\operatorname{sinc}(v)=\sin(v)/v$,

$$
Y=\frac{j}{Z_0}\left[\tan\kappa\,\operatorname{sinc}^2 v+
\frac{\operatorname{sinc}(2v)-1}{v}\right],\qquad
Z_0=\frac{\eta}{\pi}\operatorname{acosh}x .
$$

Apply the same estimator $2\delta\kappa/[\Im Y(f(1+\delta))-\Im Y(f(1-\delta))]$
to this and the full surface result. The point-drive column gives $Z_0$
directly.

## Axial quadrature and validation

Use cubic grading on each side of the branch, then Gauss panels through
$Q=\max(4N+8,\kappa+8)$. For $q>Q$ split the real Bessel product into
half the real part of $H_n^{(1)}\overline{H_l^{(1)}}$ plus half the
real part of $H_n^{(1)}H_l^{(1)}$. Integrate the smooth term with
$q=Q/u$. For the oscillatory term continue the **entire integrand**
before taking the real part. Rotate onto $q=Q+js/2$ in the analytic
right-hand region. The [outgoing Hankel factors](https://dlmf.nist.gov/10.17.i)
supply $e^{2jQ-s}$, leaving a Gauss–Laguerre integral. The evanescent
angular factors on the original real path are real. The code retains
the imaginary part from the propagating region separately.

* The [audit](evidence/audit.csv) increases all quadrature orders and
  moves the split to $5N+8$. At $x=1.1$, $N=64$, cos+dual and ±250 ppm,
  the inferred impedance agrees within $10^{-7}$ Ω. Halving the step
  moves it by 0.00083 Ω. The same audit adds a free first cosine at
  $N=256$, shifting the dual estimate by less than 0.000001 Ω.
* On the [0.5 m pair](../../galerkin/pair_reference.md) the uniform
  64-term result agrees with the independent real-axis quadrature within
  $2\times10^{-6}$ Ω. With two harmonics it gives
  $0.296429+j9.133904$ Ω. The [direct panel calculation](../../bends/methods.md#checks-on-the-operator)
  gives $0.296288+j9.130185$ Ω. The two estimates of the shift from
  uniform current differ by 38 µΩ. Refining the direct grid from 64 to
  96 outer panels changes that shift by 72 µΩ. This limits the precision
  of that cross-check.
