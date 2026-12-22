# The current transform on a ray

Use the [angular convention](../../assembly/ground/README.md#independent-calculations)
for peak phasors with time dependence $e^{j\omega t}$. For horizontal unit
direction $d$ and vertical parameter $\mu$ put

$$
u^2=1-\mu^2,\qquad
n^- = u d - \mu\hat z,\qquad
s = \hat z\times d,\qquad
p^- = s\times n^-=-\mu d-u\hat z,\qquad
\lambda=jk n^- .
$$

For real unit-current basis function $f_b$ and rigid displacement $h$, the
[transform](../../../antsolve/solvers/joint/_ground_modes.py) returns two rows

$$
B^-_{\alpha b} = \int_S (\alpha\cdot f_b(r)) e^{\lambda\cdot(r+h)}\,dS,
\qquad \alpha\in\{s,p^-\}.
$$

This dot product is bilinear. The result has units of metres. For a
propagating wave, changing the sign of real $\mu$ gives the upward
transform. For $\mu=-jx$, $x>0$, the height factor is $e^{-kx(z+h_z)}$.
At opposite azimuth the two evanescent rows become $-\overline{B_s^-}$
and $\overline{B_p^-}$. A rigid displacement $\delta h$ multiplies both
rows by $\exp(\lambda\cdot\delta h)$. Its differential multiplies them by
$\lambda\cdot\delta h$. The reaction and power calculations can use
these identities without differentiating native quadrature.

## A straight segment

Write $E(t)=\exp(X+zt)$ for a unit interval along a segment, with $X$
the exponent at the start and $z$ the exponent increment. Let $M,L,R,Q$
be the integrals of $E$ times $1,1-t,t,4t(1-t)$. Integration by parts gives

$$
M=\frac{E(1)-E(0)}z,\qquad
L=\frac{M-E(0)}z,\qquad R=\frac{E(1)-M}z,\qquad
Q=4\frac{R-L}z.
$$

Compute $E(0)$ and $E(1)$ separately from their physical heights.
An increment with real part 2000 can occur on a segment descending toward
the plane. Factoring out $E(0)$ and evaluating $\exp(z)$ would overflow.

For $|z|<2$, set $v=z/2$ and use the absolutely convergent expansions

$$
A(v)=\frac{\sinh v}{v}=\sum_{\ell\ge0}\frac{v^{2\ell}}{(2\ell+1)!},
\qquad
C(v)=\frac{A'(v)}v=\sum_{\ell\ge0}
\frac{v^{2\ell}}{(2\ell+3)(2\ell+1)!}.
$$

Changing variables to $2t-1$ gives
$(M,L,R,Q)=E(1/2)\,(A,(A-vC)/2,(A+vC)/2,2C)$.
In the constant-phase limit the four shape factors are $1,1/2,1/2,2/3$.
Physical lengths multiply all four at assembly.

## A triangle

Let $X,Y,Z$ denote the vertex exponents, including translation. Integrating
the exponential on the unit simplex gives its second divided difference

$$
F=\frac{M(Y,Z)-M(X,Y)}{Z-X}.
$$

Here $M(X,Y)$ uses the preceding line integral between the two named
exponents. This identity follows by integrating the coordinate along the
$X,Z$ edge first. It also follows from the Genocchi–Hermite formula for
the exponential in [de Boor, equation 52](https://pages.cs.wisc.edu/~deboor/sat/papers/2/2.pdf#page=19).
Differentiating under the integral brings down each barycentric coordinate.
The three moments are

$$
(F_X,F_Y,F_Z)
=\frac{1}{Z-X}\big(F-L(X,Y),\,L(Y,Z)-R(X,Y),\,R(Y,Z)-F\big).
$$

Choose the outer pair $X,Z$ with largest separation. Both inner integrals
are regular at coincident exponents. If even this largest gap is below
one, expand in $a=Y-X$, $b=Z-X$. Integrating powers on the unit simplex gives

$$
(F_X,F_Y,F_Z)
=e^X\sum_{r,s\ge0}\frac{(1,r+1,s+1)\,a^r b^s}{(r+s+3)!}.
$$

At degree $n$, the homogeneous sum $H_n=a H_{n-1}+b^n$ starts at 1.
The two weighted sums obey $U_n=H_n+aU_{n-1}$ and
$V_n=H_n+bV_{n-1}$ with the same initial value. Thus the series costs
linear work in the number of degrees.

On a physical triangle the unit-flux edge shape opposite vertex $i$ is
$\pm(r-r_i)/(2A)$. The area Jacobian cancels $2A$. Add
$\pm\sum_{j\ne i}(r_j-r_i)F_j$ to the signed edge column before
polarization. Only the two triangles incident on a shared edge contribute.

## A circular ring

Use radius $a$, tangent $t$, transverse frame $e,f$ and azimuth $\phi$.
At each arclength the radial exponent is $P\cos\phi+Q\sin\phi$ with
$P=a\lambda\cdot e$ and $Q=a\lambda\cdot f$. Define
$c_\pm=(P\pm jQ)/2$. Expand
$\exp(c_-e^{j\phi})\exp(c_+e^{-j\phi})$ in powers and retain the constant
coefficient after multiplication by $e^{\pm j\ell\phi}$. For $\ell\ge0$
the normalized angular means are

$$
G_{\pm\ell}=c_\pm^\ell
\sum_{r\ge0}\frac{(c_+c_-)^r}{r!(r+\ell)!}.
$$

These are the integer-order modified Bessel coefficients written in two
Cartesian arguments. See [DLMF 10.35.1](https://dlmf.nist.gov/10.35.E1)
and the [power series](https://dlmf.nist.gov/10.25.E2).
The expansion is regular even when one of $c_+,c_-$ vanishes. The cosine
and sine rows are $(G_\ell+G_{-\ell})/2$ and
$(G_\ell-G_{-\ell})/(2j)$. Compute both by a recurrence in $P,Q$.

The [transported current](../../bends/methods.md#surface-equation)
times area has an axial term proportional to
$(1-a\kappa_e\cos\phi-a\kappa_f\sin\phi)t$ and a hoop term proportional to
$-e\sin\phi+f\cos\phi$. The [same harmonic lift](../../../antsolve/solvers/joint/_separated.hpp)
as the interaction kernel therefore needs only one harmonic beyond the
chosen current order $m$. Straight sections reuse the transformed ring,
multiplying by exact segment moments. On an arc, integrate along
arclength with $q+2$ Gauss nodes per subinterval for ground order $q$.
A subinterval turns by at most 0.6 rad and has an exponent excursion bound
of two from $k\max(1,u)(\Delta s+a\Delta\theta)$. A request exceeding 1024
subintervals per panel raises an error.

## Large arguments and small contributions

The radial exponent has magnitude at most $\rho=ka\max(1,u)$.
For $\rho\le1.5$ the series above converges rapidly. For larger arguments
the [implementation](../../../antsolve/solvers/joint/_ground_modes.cpp)
uses periodic azimuths. A degree $n-1$ Taylor polynomial in the radial
exponent has maximum harmonic $n-1$. Multiplication by the current and
frame increases that to $n+m$. A periodic rule with more than $n+m$ nodes
therefore recovers its mean. Including the attenuation at the centre,
the absolute Taylor remainder is at most $\rho^n/n!$, since the whole
radial segment lies above the plane. Choose $n$ so this bound times
$1+2u$ is below $10^{-16}$. The quadrature and integral each incur at
most the remainder before applying the local basis factors. The bound
governs angular truncation alone. At most 384 azimuths are supported.

Shift the radial attenuation into the height factor by using the lowest
ring height $z_c-a\sqrt{e_z^2+f_z^2}$. Both exponentials then have
nonpositive real part. For panel minimum height $z_{\min}$, skip a
panel only if $kx z_{\min}>54+\log(1+2u)$. The norm of either polarization
is at most $1+2u$. The skipped contribution is bounded by $e^{-54}$ times
the integrated magnitude of that basis current on the panel. The
[height calculation](../../../antsolve/solvers/joint/_spectrum.py)
includes internal vertical extrema on turns. The skip bound is absolute,
so it does not guarantee relative accuracy near a cancellation.
