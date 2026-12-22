# Resolving the jacket next to an open rim

With opposite charges confined within one metal radius of the wide
jacket’s rim ($b/a=5.873$), **five extra radial profiles** reduce the error in
charge energy from **42% to 0.096%** at fixed axial resolution.
This comparison holds the zero end charge condition fixed. The effect
on driven antennas is much smaller. Even exact radial elimination
leaves errors in the change in impedance and in dielectric heating.

This is the [static, blocked-end control](../static.py). For the model
including the ends and time-dependent polarization see the
[straight tube comparison](../axial/README.md).

## What changes at a tip?

On a straight open tube of length $64a$, spread a unit free charge over
the first $h$ under the jacket and its opposite over the next $h$.
Use $\epsilon_r=2.3$, with air outside and in the bore. The table
reports $100(E/E_\infty-1)$ for total electrostatic energy, using
the continuous radial solution below as $E_\infty$. The
[separate meridian bounds](../principle/README.md) also consider
the cost of suppressing charge on the annular end.

| $b/a$ | $h/a$ | Base | P4 | P8 | R2 | R4 | R5 | R6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.5 | 0.5 | 5.733 | 0.052 | 0.0066 | 0.080 | 0.0116 | 0.0071 | 0.0058 |
| 1.5 | 0.05 | 40.925 | 4.972 | 0.582 | 4.980 | 0.453 | 0.135 | 0.126 |
| 5.873 | 0.5 | 41.965 | 12.155 | 2.817 | 3.383 | 0.346 | 0.096 | 0.090 |
| 5.873 | 0.05 | 56.560 | 48.639 | 38.287 | 41.994 | 17.937 | 1.466 | 1.448 |

Use 24 panels per interval and 96 more graded cubically toward the
charged pair. Halving these counts changes $E_\infty$ by less than
0.010% and R5 excess by at most 0.0065 percentage point. The last row
shows the limitation of a fixed basis as the load shrinks.

Base has one uniform axial profile. P adds the indicated number of
[integrated shifted Legendre polynomials](../principle/modes.py)
in $\eta$. R adds the first profiles in this sequence, with
$t=(r-a)/(b-a)$,

$$
g(t)=\frac{t(1-t)}{(1+|q|z)^2},\qquad
z=\begin{cases}t&q\geq 0,\\1-t&q<0,\end{cases}
\qquad q=0,2,-3,12,64,-20.
$$

The sequence samples broad variation, then successively narrower layers
at the two walls. It is an empirical choice from tests of smooth and
localized profiles. The fifth profile resolves a layer near the metal.
The sixth refines the outer wall. Integrate on each half of the section
with 24 Gauss nodes in the integration coordinate
$\log(1+64\min(t,1-t))$ for R and $t$ for P.

## Keep the two charged surfaces fixed

Use the [finite jacket](../../../antsolve/solvers/joint/_polarization.py)
on a straight open tube, with angular order zero. Write $x=r/a$,
$d=b/a$, $t=(x-1)/(d-1)$ and $\eta=(x^2-1)/(d^2-1)$. In axial
coordinate $s$ use

$$
2\pi r P_r=F=u(s)-a\sum_j g_j(x)w'_j(s),\qquad
2\pi r P_s=\sum_j g'_j(x)w_j(s).
$$

Each $w_j$ is continuous piecewise quadratic and vanishes at both rims.
The piecewise linear $u$ may jump across panels. Start with $g_0=\eta$.
All extra $g_j$ vanish at $1,d$. This preserves zero volume divergence
and leaves the charge traces $-u,u-aw'_0$ unchanged. The imposed zero
end-face charge is still a restriction.

[Eliminate the extra fluxes](profiles.py) using only the real material
energy. Let $R,A$ be the Grams of $(1,-g_0,-g_1,\ldots)$ and
$(g'_0,g'_1,\ldots)$ in $dx/(2\pi x)$. Then $A_{0j}=0$ for $j>0$
by integration. Write $H,M$ for the linear and quadratic axial masses,
$D$ for the map from $w$ to $aw'$ and $K=D^THD$. On the extra
functions diagonalize $R$ relative to $A$. For each eigenvalue
$\lambda$, subtract

$$
B^T(M+\lambda K)^{-1}B,\qquad
B=[c_1 D^T H,\ c_2 K]
$$

from the original material form. The two coefficients are the radial
inner products of the normalized mode with $1,-g_0$. Interleave
nodes and bubbles to get a pentadiagonal solve. Each added mode takes
quadratic work in panel count for the dense correction. The complex
polarization solve retains its original dimensions. The reduced material
form reproduces the integral of squared field including the eliminated
modes at stationarity.

## A radial limit at any axial resolution

Use the singular values $p$ of $H^{1/2}DL^{-T}$ with $LL^T=M$.
The derivative spans the mean-zero linear space, leaving one constant
mode of energy $\log(d)/(2\pi)$ per squared amplitude. In every other
mode minimize

$$
\frac1{2\pi}\int_1^d\left(F^2+\frac{(F')^2}{p^2}\right)\frac{dx}{x}
$$

with endpoints $F(1)=u$ and $F(d)=u-v$, where $v$ is the amplitude of
$aw'_0$. The minimizer combines $xK_1(px)$ and $xI_1(px)$.
Evaluate its energy by parts as $[FF'/x]_1^d/(2\pi p^2)$ using scaled
Bessel functions. This separates radial truncation from the finite axial
mesh and the field model. [Tests](test_profiles.py) compare the banded
elimination with a dense solve and check the ordering of the material
energies against this limit.

## How much reaches the port?

Use the three [axial Maxwell controls](../axial/README.md) and the
[archived level 3 solution](../../field/axial/levels.csv). The archive
uses the wide geometry at $L/\lambda=0.435$ with
$\epsilon_r=2.3-j0.1$. All have a 1 V peak drive across continuous
metal and insulation. For the long, short and wide cases take
$\epsilon_r=2.3-j0.01$ and the stationary impedances from the
quartic, fine and fine grids respectively. Compute
$\Delta Z=Z_{\rm jacket}-Z_{\rm bare}$ on matching metal meshes.

The following numbers are the **distance to the continuous radial
limit** in mΩ on 184 panels, using the same axial mesh at every radial
order. The final column shows how much the limiting shift itself moves
on changing the number of panels from 104 to 184.

| Case | Base | R4 | R5 | R6 | Axial change |
|---|---:|---:|---:|---:|---:|
| Long | 0.360 | 0.0029 | 0.0027 | 0.0011 | 0.520 |
| Short | 7.334 | 0.200 | 0.196 | 0.044 | 0.469 |
| Wide | 27.119 | 1.479 | 1.432 | 0.382 | 0.670 |
| Archive | 39.166 | 1.562 | 1.513 | 0.403 | 0.654 |

**Discrepancy with independent Maxwell solutions** on the same cases.
Use the magnitude of the complex shift error in mΩ and the signed
relative error in total heat at 1 V in percent.

| Case | Base shift | R5 shift | R6 shift | Limit shift | Base heat | R5 heat | R6 heat | Limit heat |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Long | 3.536 | 3.178 | 3.177 | 3.175 | −0.0200 | −0.0172 | −0.0171 | −0.0171 |
| Short | 34.520 | 27.387 | 27.244 | 27.201 | +0.1146 | +0.1848 | +0.1864 | +0.1868 |
| Wide | 81.810 | 91.138 | 91.815 | 92.062 | +0.7586 | +0.8295 | +0.8316 | +0.8322 |
| Archive | 88.107 | 75.903 | 76.520 | 76.747 | +0.6342 | +0.6834 | +0.6845 | +0.6848 |

On the wide case the base shift error is $-64.56+j50.25$ mΩ.
Taking the radial limit moves it to $-53.43+j74.97$ mΩ. The real
part improves while the reactance error grows. The energy ordering
for prescribed charge does not imply monotone accuracy for driven
currents. All variants retain the static charge interaction and
exclude annular end charges. These tests cannot separate the errors
due to those assumptions or quantify accuracy on bends.

## Replay

From the checkout with NumPy, PyTorch, SciPy and a C++17 compiler,
run the unit checks and [study](study.py). The latter also reports the
52-panel controls and heat per accepted watt. It changes only the
material matrix during each individual solve.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.sleeve.radial.test_profiles
python -m experiments.sleeve.radial.study
~~~
