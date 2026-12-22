# Elevated wire reactions over soil

The [regression case](README.md#horizontal-dipole-over-ground) at 500 mm
showed that the lumped Norton field could dominate the remaining error.
[Antsolve](../../../antsolve/solvers/integrals/spectrum.py) evaluates the
reflected wire reaction with a plane-wave integral where it is well
conditioned. A [separate reference](../../galerkin/earth_reference.md)
uses global current modes on a round tube and two real integration axes.

## Each plane wave is separable

Use wavelengths and $K=2\pi$. Let $e=(\cos\phi,\sin\phi,0)$ and
$b=\hat z\times e$. For vertical direction cosine $\mu$ write
$v=\sqrt{1-\mu^2}$. In the receiver use wave direction
$d=v e+\mu\hat z$ and TE and TM vectors $b$ and $p=\mu e-v\hat z$.
In the source use $d'=-v e+\mu\hat z$, $b$ and $p'=-\mu e-v\hat z$.
The two vertical distances to the ground add.

For the interval centered at $c$ with unit tangent $u$, length $L$ and
polarization $a$, define the three entries of its transform by

$$
F(d,a)=(u\cdot a)e^{-iKd\cdot c}L
\begin{pmatrix}
s(x)\\
i[s(x+h)-s(x-h)]/2\\
[s(x+h)+s(x-h)]/2-s(x)
\end{pmatrix},
\quad x=h(d\cdot u),\quad h=KL/2,\quad s(x)=\sin(x)/x.
$$

These integrate $1,\sin(Kt),\cos(Kt)-1$ exactly along the interval. Use
a series for $s-1$ near zero. Stack the transforms of all intervals.
With the [Fresnel conventions](../../galerkin/earth_reference.md#reflected-field)
of the reference, the reflected matrix is

$$
\frac{\eta}{2}\int_0^{2\pi}\!d\phi\int_{-i\infty}^{1}\!d\mu\,
\left[r_s F(d,b)F(d',b)^T+r_p F(d,p)F(d',p')^T\right].
$$

The transpose has no conjugation. Opposite azimuth exchanges source
and test, so we use half a turn and add the transpose. Evaluating the
source with the opposite azimuth also reverses its TE unit vector. The
minus sign in the TE matrix product compensates for that reversal.

## Contour and numerical bounds

The outgoing Sommerfeld path comes up the negative imaginary axis and
then goes from zero to one. With passive soil the vertical square root
continues into the fourth quadrant without crossing a soil branch cut.
After azimuthal averaging the odd powers of $v$ cancel. Deform the path
to $\mu=1-it$, giving $i\int_0^\infty dt$ and
$v=\sqrt{t^2+2it}$. The factor from image height $H$ decays as
$e^{-KHt}$. Since $|\operatorname{Im}v|\leq1$, the largest possible
horizontal exponential for span $D$ is $e^{KD}$. Stop at
$t=(32+KD)/(KH)$ using a lower bound on height and an upper bound on span.
This bounds the exponential alone. It is not an error estimate on a solve.

Use Gauss–Legendre in $t$ and an even periodic rule in azimuth whose
order grows with $K D |v|$. Tile by position and height to keep distant
pairs from worsening cancellation. Only quadrature and tiling decisions are
detached. Both transforms, all dimensions, directions and the overlap
weights are differentiated. Large reverse passes recompute angular blocks.

## Overlap with the table

For every wire pair let $l$ be the sum of half lengths, $a$ the sum of
radii, $H=z_i+z_j-l$ and $D=l+\sqrt{\rho^2+a^2}$, where $\rho$ is
the horizontal center separation. Apply a quintic smooth step with zero
first and second derivatives at each end of the following intervals.

| Condition | Integrated table and Norton only | Spectrum only |
| --- | ---: | ---: |
| $H-\max(0.25,24a)$ | ≤ 0 | ≥ 0.15 |
| $D/H$ for positive clearance | ≥ 4 | ≤ 2.5 |
| $D$ | ≥ 2.25 | ≤ 1.5 |

Multiply the three spectral fractions. The overlap limits are numerical
choices. They avoid slow decay at grazing incidence, lateral cancellation
and double counting the static cylinder correction. They do not mark
physical discontinuities. An explicit `KH` requests the historical
current-element cutoff and keeps the integrated table and Norton treatment
throughout. The [original controls](../ground.md#sommerfeldnorton-ground)
test that branch separately.

The [spectral tests](../../../tests/test_solver_spectrum.py) integrate the
three local basis functions by spatial quadrature on tilted wires and the
propagating and evanescent spectra on separate real axes. They also check
the perfect-image limit, angular refinement, large horizontal offsets,
an explicit cutoff, and motion of the wire geometry and overlap weights.
These tests concern the wire matrix. Point fields, surface patches and
terrain patterns have separate historical models.
