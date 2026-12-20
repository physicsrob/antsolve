# A round tube and a rectangular current basis

Use the [electric field equation](../../../research/physics/conducting-surfaces.md)
in coordinates divided by the tube half-length $L=0.25$ m, with
$K=kL$, $k=6.283185308 f/(299.8\times10^6)$ rad/m and $\eta=376.73$ Ω.
The time convention is $e^{j\omega t}$. The basic bilinear form is

$$
Z_{ab}=\frac{j\eta}{4\pi K}
\iint\left(K^2 f_a\cdot f_b-(\nabla_s\cdot f_a)(\nabla_s\cdot f_b)\right)
\frac{e^{-jKR}}R\,dS_a\,dS_b .
$$

Each $f$ is surface current times $L$ per basis ampere. $R$ is the
dimensionless separation. There is no complex conjugation in this test.

## Independent trial spaces

The [straight tube basis](../coupled/method.md) has $N$ odd orders
$n=1,3,\ldots,2N-1$ in $\cos(n\arcsin z)/n$ for each axial current
$I_m$ and divergence primitive $D_m$. Angular harmonics run from 0 to
$M$ with $D_0=I_0$. The origin of $\phi$ is along $+x$.
The axial and hoop currents times $2\pi a$ are sums of
$I_m\cos(m\phi)$ and $(a/L)(D_m'-I_m')\sin(m\phi)/m$ respectively.
The latter sum starts at 1. Taking the mean of the equal and opposite
[parallel pair equations](../coupled/pair.py) cancels the second tube,
leaving the exact circular geometry at every angular order.

For the square at $x=-d/L$, take
[rectangular rooftop currents](https://doi.org/10.1109/TAP.1980.1142390)
on a tensor grid. Let $p$ be a unit-integral pulse on a positive interval
and $h$ a continuous piecewise linear hat of height 1. Extend by reflection.
$J_z$ uses $p_y h_z$, even in both coordinates.
$J_y$ uses $h_y p_z$, odd in both. The divergence uses $p_y p_z$,
even in $y$ and odd in $z$. Interior hats enforce continuity of normal
current and no current leaves the outer boundary. No mirror condition
is imposed on the electric field across the plate.

## A separable integration rule

For the plate self term and tube–plate coupling, [plate.py](plate.py) uses

$$
\frac{e^{-jKR}}{R}=
\frac{2}{\sqrt\pi}\int_\Gamma
\exp\left(-t^2 R^2 + \frac{K^2}{4t^2}\right)dt .
$$

Start with real screening $s>0$ in $e^{-sR}/R$ and $-s^2/(4t^2)$
in the exponent. The positive real integral follows by substituting
$u=(tR)^2$ in [DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10)
with [order −1/2](https://dlmf.nist.gov/10.39.E2). As $s$ rotates to
$jK$, rotate the contour near zero too, keeping $s/t$ real there.
The final contour goes from 0 to $0.625j$, clockwise to $0.625$
on a circle, then along the positive real axis to infinity. This
choice produces the outgoing phase. Use twice the indicated Gauss
order on the first two pieces, then panels doubling in length.

A Gaussian separates over the Cartesian components. For a sheet
coordinate let $A=p'$ and $B=h''$ denote the signed masses at knots.
Use primitives $F_i$ whose $i$th derivative is $e^{-t^2 x^2}$.
Two integrations by parts for the pulse pair give $-A^T F_2 A$.
Four for the hat pair give $B^T F_4 B$, with each primitive evaluated
at knot differences. A single source integral uses $-F_1 A$ or $F_2 B$.
The self integral uses the change $t=1/u$ in the tail beyond six
inverse minimum cell widths. This retains the coincident interaction.
The [tests](test_clearance.py) evaluate a singular diagonal entry separately
by splitting a displacement rectangle at the origin and integrating
the rooftop autocorrelation.

On the tube use midpoints in $\arcsin z$ and 16 equally spaced
azimuths. In [model.py](model.py), each mutual Gaussian factor contains
$\exp(-t^2 b^2)$ with $b=d/L+(a/L)\cos\phi$. Its spacing derivative
multiplies that factor by $-2t^2b/L$. The mutual integration stops after
$t(d-a)/L$ exceeds 7. Here all displacements use identical panels.
Neither self block depends on $d$.

For the real 1 V drive vector $v$, let $x=Z^{-1}v$, $I=v^T x$ and
$Z_{\rm in}=1/I$. Symmetry gives

$$
\partial_d Z_{\rm in}=2 x_{\rm tube}^T
(\partial_d C)x_{\rm plate}/I^2
$$

for mutual block $C$. The vector and charge terms reported separately use the same
solution and both pieces of the derivative of the bilinear form.
[Power](radiation.py) uses phase integration on both physical surfaces
and projects transverse to each ray before squaring the total field.

## Independent checks

The focused tests use direct spatial integration of the outgoing
Green function and its spacing derivative for three tube–plate
entries at $d=250$ mm. Choosing a larger separation here permits a
short tensor Gauss rule. The checks probe axial current, circumferential
current and surface divergence individually. For the singular plate
self term the smallest symmetric mesh has just one current
$J_z=1-|z|$. At positive displacement $s$ its autocorrelation is
$2/3-s^2+s^3/2$ for $0<s<1$, then $(2-s)^3/6$ up to $s=2$.
The autocorrelation of its divergence is $2-3s$ then $s-2$.
A separate displacement integral using these expressions avoids
the Gaussian representation entirely.
