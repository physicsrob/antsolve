# Spatial reaction of an antenna and its floating support

The [protocol](protocol.md) fixes the two placements, powers and signs.
The main risk in this fixture is the small difference between two
large complex impedances. Solve the bare antenna at exactly the same
resolution as its loaded counterpart.

## Keep the free-space currents

Use the [previous circular doublet](../../assembly/wirecheck/README.md)
with all angular modes on every panel, together with the independent
[global expansion of the support](../../assembly/wirecheck/support.md).
The free-space self and separation matrices can be reused only when
their physical inputs and source-file digests match. The reflected
problem adds no extra restrictions to these current spaces.

An antenna over the plane tests the reflected field on its own surface
as well as on the nearby conductor. Even when the metal surfaces are
close to each other, their images here are separated by at least
1.998 m. This lets us approximate the reflected field over a whole
piece of the antenna, then integrate that interpolant against the real
current basis. The singular free-space interactions do not use this
approximation.

For each physical shape function $f_i$, let
$P_{\ell d,i}=\int f_{i,d}(\mathbf x)L_\ell(\mathbf x)\,dS$.
Here $d$ indexes Cartesian components and $L_\ell$ is a Chebyshev
cardinal function along a straight run or circular turn at a fixed
angle around the wire. Use an equally spaced angular rule. Split the
feeder legs at heights 2, 4 and 8 m and the support at 4 and 8 m in
the original coordinates, keeping the same cuts under translation.
Use one interval on each upper arm, each bend and the drive section.
The [current maps](projection.py) use 12 Gauss points on every wire
panel after these cuts. On the support, integrate the global harmonics
in the polar coordinate so the rim singularities cancel the measure.
If $c$ contains the original current coefficients, $Pc$ gives equivalent
point-current moments for interactions with the smooth field.

## Compute the reflected field in space

[The point dyad](dyad.py) uses the
[azimuthally integrated Sommerfeld kernel](../../physics/earth/derivation.md).
Let $a=k(z+z')$ and $b=k\rho$ for horizontal distance $\rho$.
Separate $\gamma=(\epsilon-1)/(\epsilon+1)$ times the exact perfect
image. Evaluate this term directly at each pair. For the residual,
integrate the Bessel moments of orders 0, 1 and 2 on the propagating
and evanescent axes. Tabulate the residual and its analytic derivatives
in $a$ and $b$ separately. Use quintic splines on a uniform grid in
$\log a$ and $b/a$. The elevated fixture permits a finite table,
$0.25\le a\le 5.5$, $0\le b/a\le0.72$. Reject evaluations outside it.

In the frame from source to receiver let $e$ be the horizontal radial
unit vector. The horizontal block is
$D_{\phi\phi}I+(D_{rr}-D_{\phi\phi})ee^T$, the horizontal-to-vertical
column is $D_{rz}e$, and the reverse row has the opposite sign. Apply
the scale $\eta k^2/(4\pi)$. For the common height derivative use
$2k\partial_a D$. When the support is the target, differentiating the
gap contributes $k e_y\partial_b D$ and the rotation
$\partial_g e=(\hat y-e_y e)/\rho$. The support self block is invariant
under horizontal translation.

[Project the reflected matrix](matrix.py) as $P^T D P$ with an
ordinary transpose. Add this to every block of the free-space operator
before [solving](solve.py). Let $W$ and $B$ be the full self matrices,
$X$ the support-by-wire block, $j$ the wire current, $c$ the support
current, $v$ the unit-voltage drive and $j_0=W^{-1}v$. Eliminate the
wire to obtain
$$
(B-XW^{-1}X^T)c=-Xj_0,\qquad j=j_0-W^{-1}X^Tc.
$$
Check both original equations. Compare impedance subtraction with the
reciprocal reaction $Z-Z_0=ZZ_0 c^TXj_0$. The total height slope is
$Z^2(P[j;c])^TD_h(P[j;c])$ and the gap slope is $2Z^2c^TX_g j$,
including the derivative of the free-space interaction. The bare
antenna has no gap slope. Both calculations retain the original
finite voltage span.

## Independently integrate power

[The radiation calculation](radiation.py) forms the two current
transforms directly along each direction, then projects onto TE and TM.
Combine direct and reflected fields before squaring for the sky
integral. Use the two tangential
[transmitted-field admittances](../../assembly/ground/README.md#power-for-every-drive)
to integrate downward power separately on real $\mu$ and
$\mu=-jx$, $x>0$. Compute the oblique components from the resulting
Cartesian field in the original coordinates. A separate control repeats
these calculations on direct physical samples from the solved currents,
including all wire and support modes.

## Planned independent variations

Hold all other settings fixed when changing one row. The power checks
reuse the currents. Support-only changes reuse the same unloaded record.
The common-height translation preserves all free-space operators.

| Change | Lower or separate check | Primary |
| --- | --- | --- |
| Doublet panels | 196 | 294 |
| Doublet angular cutoff | 1 | 2 |
| Doublet self integration | 8 | 10 |
| Support axial cutoff | 40 | 64 |
| Support angular cutoff | 2 | 3 |
| Support self integration | Original spectral rule | Refined spectral rule |
| Free-space mutual integral | Original lower rule | Original refined rule |
| Axial interpolation nodes, long runs / bends and drive | 8 / 6 | 12 / 8 |
| Ring nodes, wire / support | 6 / 8 | 8 / 10 |
| Sommerfeld Gauss order / tail exponent | 12 / 30 | 16 / 38 |
| Spline intervals, height / ratio | 64 / 26 | 96 / 40 |
| Power Gauss order / azimuth count / tail exponent | 10 / 24 / 30 | 14 / 32 / 38 |
| Source moments in the power calculation | Direct surface integration | Projected moments |

The four reflection-specific checks apply only above soil. The
[free-space settings](../../assembly/wirecheck/doublet.py) also apply
to the reference without ground. A bound on the last observed change
is a resolution check for these placements. It cannot detect errors
common to the doublet basis and its self interaction.

## Independent controls

* [Compare the spatial table](test_reflection.py) against direct
  integration with an additional asymptotic subtraction. Check both
  derivatives by centered differences and swap source and receiver for
  reciprocity.
* [Compare the compressed currents](test_projection.py) to direct
  integration of random complex wire and support coefficients. Check
  the ordinary transpose against the same test fields. An initial probe
  used $-jx$ for the vertical component of the downward **direction**.
  At large $x$ this grew exponentially above the plane and the check
  failed. The downward direction has component $-\mu=+jx$, giving
  decay $e^{-kxz}$ for $z>0$. Correcting the probe passed the original
  $10^{-7}$ relative tolerance. The radiation integral already used
  the decaying sign.
* [Move five synthetic current modes](test_matrix.py) and compare
  solved impedance differences with the reciprocal slope formulas.
* [Check integrated power](test_radiation.py) first for a prescribed
  vertical moment, then for a coherent group of complex dipole moments.
  In the latter case the reflected work must equal the change in total
  outgoing and transmitted flux on introducing soil.
