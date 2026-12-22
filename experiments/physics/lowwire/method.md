# A spectrum for the full length of a low tube

Keep the [registered straight dipole](../../solvers/default/ground-protocol.md)
and [open-rim current space](../../galerkin/reference.md). The old
[polar spectrum](../../galerkin/earth_reference.md) truncates reflection
at 80 modes. Large horizontal wave numbers contribute much closer to
earth. A polar grid would need to sample a rapidly oscillating transform
both radially and in azimuth. Instead make the axial wave number one of
the coordinates. Then every axial basis product sees the same transverse
integral.

## Matrix

Use peak phasors with $e^{+i\omega t}$ and origin on the plane. In units
of the half length $L=0.25$ m let $h=H/L$, $a=0.001/L$, $K=kL$,
$q=k_xL$, $p=k_yL$, $b=\sqrt{|K^2-q^2|}$ and
$\mu=\sqrt{K^2-q^2-p^2}/K$. Both vertical roots have positive real or
negative imaginary part. Use $\eta=376.73$ Ω and $k=6.283185308(300/299.8)$
rad/m. The [ground note](../../../research/physics/sommerfeld.md) gives
$r_s,r_p$ in our convention. The decomposition follows
[MIT 6.635, equations 1–2](https://ocw.mit.edu/courses/6-635-advanced-electromagnetism-spring-2003/be2e3d960ea741a50e6247c590739de2_Mar03.pdf)
with phasors conjugated.

For even axial currents with transforms $B_n(q)$ add
$\int_0^\infty B_m B_n F(q)\,dq$ to the free-space reaction. The axial
transform is $\pi n J_n(q)/q$ for odd $n$ in the global calculation. Define
$C=q^2/(p^2+q^2)$, $S=1-C$ and $D=S r_s-C\mu^2 r_p$. The phase average
around each ring is $R=J_0(ab)$ for $q<K$ and $I_0(ab)$ otherwise.
Integrating one quadrant and using reflection symmetry gives

$$
F(q)=\frac{\eta K}{2\pi^2}R^2
\int_0^\infty D e^{-2iKh\mu}\frac{dp}{K\mu}.
$$

The measure simplifies under these substitutions.

| Region | $p$ | $K\mu$ | Measure |
|---|---|---|---|
| $q<K$, propagating | $b\sin u$ | $b\cos u$ | $du$, $0<u<\pi/2$ |
| $q<K$, evanescent | $b\cosh u$ | $-ib\sinh u$ | $i\,du$, $u>0$ |
| $q>K$ | $b\sinh u$ | $-ib\cosh u$ | $i\,du$, $u>0$ |

[The quadrature](spectrum.py) combines ring growth with height attenuation
before exponentiation. At small $q$ it splits the evanescent axis at
grazing and near the ordinary-soil branch. At $q>8$ it stops 42 decay
lengths beyond the start of the transverse integral. In $q$ use Gauss
panels with fourth-power grading at $K$. Each current has axial support
$[-1,1]$, so the product of transforms has bandwidth 2 in $q$. Blend
the Gaussian rule into a midpoint grid of step 2 from $q=64$ to 128
using the regularized beta integral $I_{(q-64)/64}(10,10)$. The multiplier
$F$ is not bandlimited. The live check compares against Gauss panels
all the way out.

The refined rule uses 18 Gauss points per panel, with axial cutoffs
2048 and 16384 at 3 and 1.05 radii. At 512 modes repeat with order 14,
midpoint step 1 and half those cutoffs. The free-space matrix uses the
[existing high-frequency subtraction](../../galerkin/reference.md#spectral-kernel)
and its 16384 cutoff throughout. Retain every current mode in the
reflected reaction. The [solve](solve.py) uses $M c=v$ with $v$ the
mean of each basis function on the voltage span. At one volt,
$Z=1/(v^T c)$. Since $M$ is complex symmetric and $v$ is independent of
height,

$$
\frac{dZ}{d\log H}=Z^2 c^T\frac{dM}{d\log H}c .
$$

The differentiated spectral kernel inserts $-2iKh\mu$ under the integral.
This is a change in center height, holding radius fixed. The live
check compares against new solves at $H e^{\pm 0.0001}$.

## Power and radius

Integrate the sky and propagating ground flux in the original polar
coordinates, using [both polarizations](../../galerkin/earth_reference.md#a-separate-energy-check)
and 24 Gauss points per panel with 24 midpoint azimuths per quadrant
(16 each on the alternate grid). For the evanescent part integrate the
[transmitted-field admittances](../earth/derivation.md#horizontal-tube-correction)
on the Cartesian grid with $|B^T c|^2$. This shares the near-field
quadrature with the reaction. Compare the sum with half the real part
of the port current. Check the complex field pair, integrated power
and port response under refinement as separate tests.

For the radius test let $F_0$ use $R=1$ and let $T$ be the static axial
image of the charge term. Using the
[modified Bessel integral](https://dlmf.nist.gov/10.32.E9),

$$
T=\frac{i\eta K}{2\pi^2}\frac{\epsilon-1}{\epsilon+1}
\frac{q^2}{K^2} K_0(2 h q).
$$

The static correction adds $(I_0(aq)^2-1)T$ to $F_0$. The dynamic
correction adds another
$a^2[(q^2-K^2)F_0-q^2T]/2$, the same approximation as in the
[prescribed-current study](../earth/derivation.md#horizontal-tube-correction).
Differentiate $K_0$ using $-K_1$. Solve anew for every variant. All
these tests retain the full ring in the free-space block and in the
outgoing power readout. Power mismatch for a modified reflected kernel
therefore measures inconsistency with the ring model.

## Comparison on the same mesh

[The local study](splines.py) takes Antsolve's open-end grading, trial
coefficients, free-space matrix and drive weights. It uses even
combinations of mirror-related columns and integrates each local
$1,\sin kt,\cos kt-1$ against $\cos(qx/L)$ by shifted sinc functions.
Adding the spectral matrix above replaces **all** reflected terms,
including the image contribution of the cylinder correction. Check
the unrestricted and symmetry-reduced free-space admittances first.

The GN 2 rows use the unmodified Antsolve port and field samples. The
air integral uses its line-current convention. Reconstruct the even
transform on the same polar panels as the reference and check its two
field samples against the public solver. Ground power for GN 2 is
accepted power less air power. Its transmission split and slope columns
are blank. For spectral rows the reported power balance always uses
the unmodified ring fluxes.
