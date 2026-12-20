# A global cylinder beside a swept doublet

The [fixture](protocol.md#doublet-and-isolated-support) asks whether a
passive, unconnected support can change the feed impedance. The energy
test alone cannot settle this. Reciprocity can hold after removing all
coupling between the objects.

[system.py](system.py) takes the doublet self matrix $W$ and basis
maps from the [earlier bend study](../../bends/methods.md#surface-equation).
The wire has a true circular surface, a quadratic axial mean,
piecewise linear axial harmonics and independent charge coefficients.
Both calculations share that space and the treatment of singular
interactions on the doublet. A matching bare result checks dimensions,
voltage, currents and conventions. A common error in that self matrix
could remain.

We change the basis, integral and quadrature for the passive support.
We also compute the entire mutual reaction and its derivative separately
in physical space. No installed solver modules participate.

## The passive cylinder

Let the center be $(0,0.036+h,8)$ m, half-length $L=6$ m and radius
$a=0.010$ m. Use $t=(z-8)/L=\cos\theta$, $\kappa=kL$ and $\rho=a/L$.
For the axial current through a ring, use independent real Fourier
functions $1,\cos m\phi,\sin m\phi$ with complex axial coefficients
$U_{jn}$ multiplying

$$
f_n(t)=\sin(n\theta)/n,\qquad n=1,\ldots,N.
$$

This enforces zero axial flow through the open rims. Write the integrated
charge factor $2\pi a L\,\nabla_S\cdot J$ using the same angular order
and coefficients $D_{jn}$ multiplying $g_n=-\cos(n\theta)/\sin\theta$.
For $n>0$, $g_n=f_n'$. In the mean set $D_{0n}=U_{0n}$. For
nonconstant angular functions include a free $n=0$ charge coefficient.
Its ring integral is zero. Omitting it would constrain the axial
integral of each angular charge harmonic.

The coefficients of $2\pi a J_\phi$ are then $\rho(D-U)/m$ times $g_n$
in the rotated angular functions $\sin m\phi,-\cos m\phi$. Use $U_{j0}=0$
and separate free coefficients for mean hoop current. The inverse
square-root behavior cancels against the measure $L\sin\theta\,d\theta$
in point integration.

[mast.py](mast.py) extends the [pair method](../../physics/coupled/method.md)
to asymmetric loading, both parities, both angular phases and mean hoop
current. With the positive Fourier exponent the transforms of $f_n$ and
$g_n$ are $\pi i^{n-1}J_n(q)/q$ and $-\pi i^nJ_n(q)$.
Each pair of orders contributes the factor
$\cos((n-\ell)\pi/2)J_n(q)J_\ell(q)$, so only opposite parities decouple.
For $\beta=\rho\sqrt{q^2-\kappa^2}$ on the outgoing branch, define
$R_m=I_m(\beta)K_m(\beta)$ and

$$
C_0=R_0/(2\pi),\quad H_0=R_1/(2\pi),\qquad
C_m=R_m/(4\pi),\quad H_m=(R_{m-1}+R_{m+1})/(8\pi)\quad(m>0).
$$

For a given angular phase and order, multiply the Bessel factor by

$$
\frac{j\eta\pi}{\kappa}
\left[\frac{\kappa^2}{q^2}C_m U_n U_\ell-C_mD_nD_\ell+
\kappa^2 H_m V_n V_\ell\right]
$$

and integrate on $q\ge0$. Here $V_n$ is the hoop coefficient above.
The tail uses the pair calculation's Hankel rotation. The two drive
symmetries in that calculation also supply a test. Averaging their
matrices cancels the other cylinder and must give this operator on the
shared subspace, after changing the signs of alternating modes.

## The independent mutual reaction

For each wire sample [reactions.py](reactions.py) integrates against the
whole cylinder first. Write the displacement from the support axis to the
sample as $(r\cos\psi,r\sin\psi)$. An angular offset $\delta$ from that
direction gives

$$
R^2=(z-8-L\cos\theta)^2+(r-a)^2+2ar(1-\cos\delta),\qquad
G=e^{-jkR}/(4\pi R).
$$

A periodic midpoint rule in relative angle gives the cosine moments of
$G$. Rotate them through $\psi$ to obtain the physical cosine and sine
moments. The hoop tangent contributes just the neighboring angular orders.
Differentiate both $r$ and $\psi$ when translating along $+y$,

$$
r_h=-\sin\psi,\quad \psi_h=-\cos\psi/r,\qquad
G_r=-(1+jkR)G(r-a\cos\delta)/R^2 .
$$

A cosine transform on the midpoints of $[0,\pi]$ produces the axial
moments. The axial weight $f_n\sin\theta$ uses the difference of orders
$n-1,n+1$ divided by $2n$. Charge and hoop use just order $n$. We choose
the sample count for each location using the estimated distance
$|\operatorname{Im}\arccos((z-8+j(r-a))/L)|$ to the nearest singularity.
This rule is checked by changing the quadrature.

Finally apply Gauss integration along the swept wire, shortening the
intervals near the support, and a periodic angular rule on the wire.
Test all current components and surface divergence. The axial vector
weight in a turn contains $1-a_w\boldsymbol\kappa_w\cdot\hat r_w$.
Omitting the wire radius $a_w$ in an early implementation produced a
24.68% error in the radiation cross term on a small bent-wire test.
The [focused tests](test_support.py) now also evaluate the full complex
reaction by direct quadrature of both surfaces and compare the spacing
derivative with fresh translated operators.

## Coupled response

Let $X$ have support rows and doublet columns, $B$ be the support
matrix, and $v$ test the unit drive. We use an ordinary transpose for
reciprocity. With $j_0=W^{-1}v$ and $P=W^{-1}X^T$, solve

$$
(B-XP)c=-Xj_0,\qquad j=j_0-Pc.
$$

This retains all repeated interactions. Check the full residual, the
impedance change by subtraction and by reaction, and the derivative

$$
Z_0=1/(v^Tj_0),\quad Z=1/(v^Tj),\qquad
Z-Z_0=ZZ_0 c^TXj_0,\quad \partial_h Z=2Z^2c^TX_hj.
$$

For the power check integrate radiation from both physical current
distributions together. The oblique pattern comparison normalizes each
configuration to one accepted watt and retains its global phase.

## Refining the first prediction

Keep [the first calculation](support-first.csv) with the 196-panel
doublet and a support cutoff of 2. The change from 98 to 196 doublet
panels moved the common current by 9.27 nA, above the allowed 5 nA.
Changing the support cutoff from 1 to 2 moved the impedance difference
by 3.14%, the derivative by 4.73% and the field difference by 1.86%.
These exceed their independent refinement budgets. The impedance of
the entire antenna moved by less than 0.026% in every check.

For the next prediction refine each failing resolution by one level.
Use 294 panels and a support cutoff of 3. Vary the doublet mesh back
to 196 at fixed support resolution and the support cutoff back to 2 at
fixed doublet resolution. Repeat the other variations on the refined
geometry. Keep the original physical clearances, error floors and limits.
