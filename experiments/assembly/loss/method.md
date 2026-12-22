# Local impedance of a round conductor

[Results](README.md) · [Implementation](../../../antsolve/solvers/joint/loss.py) · [Checks](study.py)

## Which current multiplies the impedance?

Use peak phasors with $e^{j\omega t}$ and nominal $\mu_0=4\pi\,10^{-7}$ H/m.
A surface integral equation in air replaces the metal volume by air.
The equivalent current is the jump in tangential magnetic field between
the metal and that replacement at the same tangential electric field.
[Patel, Gustavsen and Triverio, equation 13](https://arxiv.org/pdf/1303.5452#page=6)
give the axial Fourier response of a circular conductor. We take its
transverse quasistatic limit locally.

Let $\delta=(\pi f\mu_0\sigma)^{-1/2}$ and $z=(1+j)a/\delta$, with $a$
the outer radius. For a long solid straight wire with negligible displacement
current inside, the regular axial electric field for angular harmonic $n$
varies with $\rho=r/a$ as $I_n(z\rho)$, the modified Bessel function.
In the air replacement it varies as $\rho^n$. Subtract the logarithmic
derivatives at unit radius to get the sheet admittance.

$$
\frac{K_{s,n}}{E_{s,n}} =
\frac{zI_n'(z)/I_n(z)-n}{j\omega\mu_0a}
=\frac{zI_{n+1}(z)}{j\omega\mu_0a I_n(z)},\qquad
Z_n=\frac{E_{s,n}}{K_{s,n}}=\frac{z}{a\sigma}\frac{I_n(z)}{I_{n+1}(z)}.
$$

For uniform circulation, $E_\phi$ varies as $I_1(z\rho)$ inside and as
$\rho$ in air. The axial magnetic field is proportional to
$r^{-1}\partial_r(r E_\phi)$. The difference gives
$K_\phi/E_\phi=(zI_0/I_1-2)/(j\omega\mu_0a)=1/Z_1$.
In [the volume test](study.py) the boundary field is 1 V/m. The independent
heat per metre is
$\pi a^2\sigma\int_0^1 |I_1(z\rho)/I_1(z)|^2\rho\, d\rho$.

Use the [large-argument expansion](https://dlmf.nist.gov/10.40.E1)
of $I_0/I_1$ through inverse power 16 and the
[order recurrence](https://dlmf.nist.gov/10.29.E1) upward through $n=9$.
The [unit tests](../../../tests/joint/test_loss.py) work down from order
512 with a continued fraction. In the supported regime $a/\delta\ge20$,
the same expansion covers the entire range, including the old
[skin-effect switch](../../physics/loss/README.md). The other checks are
an inside bend radius of at least $20\delta$, $ka\le0.2$ and
$\sigma\ge10^4 k/\eta$. These keep the cross section electrically small
and make penetration and displacement-current corrections local and small
on the stated scales. They provide no error bound at a rim or a feed.

## Integrating a bent path

Follow the [round-current convention](../../bends/methods.md#surface-equation).
Write $B=aH$, with $H$ the hoop coefficient, and let
$h=1-a\boldsymbol{\kappa}\cdot\hat r$ be the longitudinal scale factor.
In the axial and hoop directions the sheet current components are
$I/(2\pi a)$ and $B/(2\pi a h)$. Use $\langle\cdot\rangle$ for the angular
mean. With $I_n^c,I_n^s$ now the cosine and sine current amplitudes,
the impedance form per unit centerline length is

$$
\frac{1}{2\pi a}\left[
 Z_0\left\langle h|I|^2+\frac{|B|^2}{h}\right\rangle
 +\frac12\sum_{n=1}^m (Z_n-Z_0)(|I_n^c|^2+|I_n^s|^2)
 +(Z_1-Z_0)|\langle B\rangle|^2
\right].
$$

The last term is absent when $m=0$ has no circulation unknowns. The
base term sees the exact curved surface area. The two excess terms retain
their straight-cylinder values through a turn. They recover the straight
limits continuously and preserve reciprocity and positive dissipation.
Nonuniform hoop currents have only the base response. Cross-sectional
coupling due to curvature and longitudinal variation of the fields in
the metal are omitted.

Products of the axial polynomials integrate exactly. The angular Grams
use Fourier moments through $2m$. With
$b=a(\kappa_1+j\kappa_2)$ and $s=\sqrt{1-|b|^2}$ the Poisson kernel gives
$\langle e^{jn\phi}/h\rangle=(b/(1+s))^n/s$ for $n\ge0$.
Apply the real current lift to both trial and test functions. Add the
resulting complex symmetric matrix $Z$ to the field equation before
solving. Compute the heat for the resulting current $i$ as
$\tfrac12\operatorname{Re}(i^H Z i)$. This accounts for redistribution
and the voltage drop in the same calculation.

## Two infinite conductors

Project the installed matrix onto the mean and facing axial cosine
currents. Use a one-metre ramp, a one-metre plateau and a one-metre
ramp down, keeping the hoop flow zero. Divide out the squared envelope
integral $5/3$ m to recover the per-length matrix $D$. For this straight
path it is diagonal, with $D_0=Z_0/(2\pi a)$ and $D_n=Z_n/(4\pi a)$
for $n>0$.

Normalize each wire to its own current, with peak mean magnitude 1 A
and relative sign $\epsilon=\pm1$. The equal-current case assumes a
distant return. Let $x$ be the axis spacing in diameters and
$p=n+\ell$. Expanding the two-dimensional logarithmic kernel in
facing cosines gives the interaction $T$ and the solve for nonuniform
coefficients $c_n$.

$$
 T_{n\ell}=\epsilon\binom{p}{n}(2x)^{-p}/p,\qquad
 \left[\operatorname{diag}\left(\frac1n+\frac{4D_n}{jf\mu_0}\right)+T\right]c
 = b,\qquad b_n=-2\epsilon(2x)^{-n}/n,\quad n,\ell\ge1 .
$$

The spacing derivative uses the same matrix with right hand side
$b_x-T_x c$, where $(T_x)_{n\ell}=-pT_{n\ell}/x$ and
$(b_x)_n=-n b_n/x$. Restore $c_0=1$ to get the heat for both wires
$c^H\operatorname{Re}(D)c$ and its derivative
$2\operatorname{Re}(c_x^H\operatorname{Re}(D)c)$.
The scalar control gives every harmonic the same sheet impedance $Z_0$
and solves the same coupled equations again.

The [separate calculation](../../physics/loss/section.py) matches the
regular interior and scattered exterior fields directly at each boundary.
Heat from its voltage agrees with the inward electromagnetic flux and
with 192-point radial Gauss integration of $\sigma|\mathbf E|^2/2$.
The [data](pair.csv) give reference power and derivative, then signed
relative errors for each angular truncation. The finite-difference
columns use steps of $10^{-4}$ and $5\times10^{-5}$ times the gap.
