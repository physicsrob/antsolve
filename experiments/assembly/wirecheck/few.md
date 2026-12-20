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

## The fixed proposal passes the independent check

The [first predictions](narrow.csv) put the change at **5.00075%**
at 4.440 mm. Both side points and all three analytic derivatives show a
larger effect as the conductors approach. No additional gap was fitted.

| Clearance in mm | Feed impedance in Ω | Change in Ω | Relative change | Slope of impedance in Ω/mm |
| ---: | ---: | ---: | ---: | ---: |
| 4.218 | 360.66 − j880.28 | 2.884 + j52.426 | 5.25587% | −0.461 − j11.915 |
| 4.440 | 360.56 − j882.83 | 2.783 + j49.879 | 5.00075% | −0.445 − j11.046 |
| 4.662 | 360.47 − j885.19 | 2.687 + j47.515 | 4.76392% | −0.428 − j10.266 |

The table uses millimetres. The file uses metres. At 4.440 mm the
derivative of the relative change is −11.0654 per metre. The feed
accepts 198.24 µW for the 1 V peak excitation. With both fields scaled
to one watt, the oblique changes are $0.07107-j0.08121$ V along $p$
and $-0.00595+j0.01496$ V along $q$. The signed current half-sum at
8 m is $14.708-j0.916$ µA at the applied voltage.

Across the three gaps and all central variations, the largest difference
between integrated radiation and feed work is below $3.2\times10^{-11}$%
of feed work. The full equation residual is below $8.4\times10^{-12}$,
and direct impedance subtraction agrees with the support reaction within
$3.9\times10^{-9}$ Ω.

The doublet panel count produces the largest variation in all nine
observables. This includes 0.2793% in the current half-sum and 0.0675%
in the change of the field vector. Each variation meets its separate
budget. The absolute equivalent gap changes sum to **0.00105 mm**,
below the 0.222 mm limit. This is a refinement measure for this model.
A shared error in the doublet self interaction remains possible.

| Refinement | Change of complex ΔZ | Change of its slope | Equivalent gap change in mm |
| --- | ---: | ---: | ---: |
| Doublet panels | 0.01739% | 0.03928% | 0.0006304 |
| Doublet angular cutoff | 0.00841% | 0.03223% | 0.0003795 |
| Support axial cutoff | 0.000462% | 0.000701% | 0.0000167 |
| Support angular cutoff | 0.000455% | 0.00369% | 0.0000206 |
| Each of five quadrature checks | <0.000001% | <0.000001% | <0.00000001 |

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

## Reproduce

The [comparison](narrow_check.py) and [record tests](test_narrow.py)
need only the Python standard library. Run them from the repository root.

~~~sh
python -m experiments.assembly.wirecheck.narrow_check
python -m unittest experiments.assembly.wirecheck.test_narrow
~~~

The full calculation needs NumPy, SciPy and a C++17 compiler with
OpenMP support for the archived bend integrals. The cache is optional.
It can use the same folder as the earlier check and keeps several
gigabytes of reusable matrices.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.assembly.wirecheck.test_parallel
python -m experiments.assembly.wirecheck.narrow "$out" --cache "$out/blocks"
python -m experiments.assembly.wirecheck.narrow_check --directory "$out"
~~~

To run the [calculation](narrow.py) in parts, use `--part` with
`center`, `spectral`, `wire_axial`, `mutual_angular`, `mutual_axial`,
`mutual_far`, `nearer` and `farther`. Use `--part join` to collect the
records from the same output directory.
