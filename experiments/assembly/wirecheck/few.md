# A separate check at a few millimetres

Keep [the first range and both endpoint calculations](README.md#a-separate-metal-support).
The follow-up uses the same perfect conductors in free space at 7.1 MHz.
The candidate team provides a single fixed clearance of **4.440 mm**.
The two checks either side are at 4.218 and 4.662 mm. Measure only these
three points. Keep the first predictions and do not fit another gap.

Apply [the original comparison limits](protocol.md#fixed-scales-and-decisions)
including both complex field components and the signed ring currents.
Use the full set of independent variations at the centre. At either side
use the same final settings as the centre. Require increasing relative
impedance change inward, the derivative to agree with both secants, a
central magnitude ratio between 0.045 and 0.055, and a sum of equivalent
gap changes below 5% of the proposal. Compute each equivalent change by
dividing the absolute change of the ratio by the magnitude of its
central derivative. Keep the central derivative larger than the sum
of its absolute refinement changes. A passing local check has no
implication for other installations, ground connections or global extrema.

## Resolution before prediction

Use the same [doublet and cylinder basis](support.md) and the same
positive real scaling to one accepted watt. The passive support has
both angular phases, both axial parities and mean hoop current. Retain
all doublet basis functions including every turn. Compare each lower
setting separately to the final calculation with everything else fixed.

| Change | Lower setting | Final setting |
| --- | --- | --- |
| Doublet panels | 196 | 294 |
| Doublet angular cutoff | 1 | 2 |
| Doublet self integration | 8 | 10 |
| Support axial cutoff | 64 | 96 |
| Support angular cutoff | 12 | 16 |
| Support spectral integration | 32 / 16 / 4 / 96 / 24 | 40 / 20 / 5 / 120 / 32 |
| Mutual angles on near leg, support × wire | 64 × 12 | 96 × 16 |
| Mutual angles on opposite leg, support × wire | 40 × 8 | 48 × 10 |
| Mutual polar Gauss order along the support | 8 | 10 |
| Mutual quadrature on the rest of the doublet | 6 / 8 / 18 / 18 | 8 / 10 / 20 / 22 |

Both leg angular rules change together. The support spectral settings are
the branch, ordinary panel, split, smooth and rotated parameters of the
[cylinder study](../../physics/coupled/method.md). The final row gives
the wire Gauss order, wire ring count, half the support ring count and
the axial alias exponent in [the earlier reaction](support.md).

## Integrate the long, close legs first

At a few millimetres the pointwise method in [the first check](support.md)
would have to sample both straight legs and the support densely along
their common length. Instead, [line.cpp](line.cpp) integrates the three
axial moments for each straight wire panel at a given pair of ring
angles and a given point on the support.

For a panel of length $\ell$ let $x=a+\ell u$, $0\le u\le1$, denote
axial separation in its positive direction. Set $b=a+\ell$,
$R=\sqrt{x^2+r^2}$, where $r$ is transverse separation, and write
$[f]=f(b)-f(a)$. Define $I_n,J_n,H_n$ as the integrals of
$R^{n-1}$ against $1,x,x^2$ from $a$ to $b$. The static term has
$I_0=[\operatorname{asinh}(x/r)]$ and $I_1=\ell$. Integration by parts gives

$$
I_n = \frac{[x R^{n-1}]+(n-1)r^2 I_{n-2}}{n},\quad n\ge2,
\qquad J_n=\frac{[R^{n+1}]}{n+1},\qquad
H_n=\frac{[xR^{n+1}]-r^2 I_n}{n+2}.
$$

Use $\mathbf v_n=(I_n,(J_n-aI_n)/\ell,(H_n-2aJ_n+a^2I_n)/\ell^2)$
for the moments in $1,u,u^2$. Then $c_n=(-jk)^n/n!$ gives the Green
moments $\sum_{n=0}^{24} c_n\mathbf v_n/(4\pi)$. On the two straight
runs $kR<1.9$. This short series includes every basis term, with the
singular static integral evaluated separately. Convert the three
moments to the interpolation weights for $u=0,1/2,1$ so that the same
wire maps used elsewhere apply directly.

For translation along $+y$ let $s=y_{\rm support}-y_{\rm wire}$.
Then $\partial_h r^2=2s$, with

$$
\partial_h (I_0,J_0,H_0)
=s\left(-[x/R]/r^2,\;[1/R],\;[x/R]-I_0\right).
$$

The derivative of the dynamic part reuses the very same integrals,

$$
\frac{-s k^2}{4\pi}\sum_{n=0}^{24}\frac{c_n}{n+2}\mathbf v_n.
$$

[The projection](parallel.py) takes periodic Fourier moments on both
rings and integrates the remaining support coordinate
$z=8+6\cos\theta$ by Gauss quadrature. Subdivide around each projected
panel endpoint, with distances doubled successively from the nearest
complex singularity. Retain the previous spatial reaction on the arms,
turns and short end sections. The [tests](test_parallel.py) compare
the axial moments and their derivatives to direct integration, the full
complex panel reaction to the earlier sampled evaluator at larger
clearance, and the last sine and cosine sensitivities on a close panel
to translated operators.

## Keep every support harmonic in the solve

In [the block equations](support.md#coupled-response), $B$ separates by
azimuthal order and phase. The [new elimination](narrow_system.py)
accumulates $X^T B^{-1}X$ one phase at a time. Solve
$(W-X^TB^{-1}X)j=v$ once for each requested configuration, then
recover $c=-B^{-1}Xj$. This retains the repeated interaction between
every wire and support mode. Use both original equations for the
residual, retain the transpose reaction and analytic derivative, and
integrate radiation from the two current distributions together. The
small-system test compares this elimination to eliminating the entire
wire, including separate restrictions of the modal spaces.
