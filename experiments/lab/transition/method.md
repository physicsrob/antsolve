# Complementary electrostatic energies on a cylindrical sheet

Length is in metal radii $a$. Use the actual free charge in the field
solve, including charge on both sides of every material edge. The metal
boundary condition belongs in the eventual antenna solve. At this stage
the interior is air and the sheet carries an imposed charge, as in the
[bare ring and annular controls](../../physics/jacket/annulus.py).

Write its surface density as
$Q_0 q(z)e^{im\theta}/(2\pi a^2)$. For axisymmetry $q=I'$ with $I$ a
continuous piecewise-linear current vanishing at the outer knots. This
choice makes the integrated charges on a triangular current's two
halves exactly $+Q_0$ and $-Q_0$. We use the same axial profiles to test
$m>0$. Normalize the potential by $Q_0/(2\pi\epsilon_0 a)$ and the
displacement by $Q_0/(2\pi a^2)$. With these conventions the energy is

$$
W=\int q^* u(1,z)\,dz
=\int \epsilon |\nabla_m u|^2 r\,dr\,dz
=\int |\mathbf d|^2 r/\epsilon\,dr\,dz,
\qquad \nabla_m=(\partial_r,im/r,\partial_z).
$$

Here $\epsilon$ is the real relative permittivity and
$\mathbf d=-\epsilon\nabla_m u$. The physical electrostatic energy
for a real charge with this RMS angular normalization
($1$ for $m=0$, $\sqrt{2}\cos(m\theta)$ for $m>0$) is
$Q_0^2 W/(4\pi\epsilon_0 a)$.

## The two bounds

The complementary variational principles use
[electric displacement constrained by Gauss's law](https://arxiv.org/abs/1211.6601).
[Specogna](https://doi.org/10.1002/nme.3089) discusses complementary
electrostatic discretizations. The following construction fixes free
charge throughout the comparison.

For every continuous potential $v$ vanishing on the artificial exterior
and every displacement $\mathbf d_h$ satisfying Gauss's law exactly,

$$
2\operatorname{Re}\int q^*v(1,z)\,dz -
\int \epsilon|\nabla_m v|^2 r\,dr\,dz
\ \le W\le\
\int |\mathbf d_h|^2 r/\epsilon\,dr\,dz .
$$

Extend $v$ by zero. Also extend $\mathbf d_h$ by zero, imposing zero
normal flux on that exterior. The extended potential has a
square-integrable gradient and the displacement adds no surface charge.
Subtract the left expression from the right and integrate by parts. The gap is
$\int|\mathbf d_h+\epsilon\nabla_m v|^2 r/\epsilon\,dr\,dz$.
Taking either trial field equal to its exact counterpart in the full
space proves both bounds. Net neutrality permits the zero exterior
flux. A net charged object would need an exterior flux carrying the
known total charge.

[The implementation](variational.py) maximizes the left expression with
continuous tensor cubics. For $m>0$ their trace on the axis is zero.
The right side is minimized separately. Write $R=r d_r$, $Z=r d_z$.
Across the sheet require $[R]=q$. Elsewhere require normal continuity,
including the dielectric boundary. Inside each cell,

$$
\partial_r R + \partial_z Z + im d_\theta=0 .
$$

* For $m=0$ use $R=\partial_z\psi$, $Z=-\partial_r\psi$,
  $d_\theta=0$. Give the streamfunction the jump $[\psi]=I$.
  Continuous cubics away from the jump enforce the divergence equation
  and all other normal continuities. The first radial element uses
  shapes vanishing quadratically at the axis. The quadratic energy
  density in the meridian is $|\nabla\psi|^2/(\epsilon r)$.
* For $m>0$ use tensor degrees $(p,p-1)$ for $R$ and $(p-1,p)$ for
  $Z$ with $p=3$. Share only normal components, as in a
  [Raviart–Thomas element](https://defelement.org/elements/raviart-thomas.html).
  Use $R=0$ on the axis and give $Z$ a radial factor on the first cell.
  Set $d_\theta=i(\partial_r R+\partial_z Z)/m$ pointwise.
  The resulting energy density is
  $[(|R|^2+|Z|^2)/r+r|\partial_r R+\partial_z Z|^2/m^2]/\epsilon$.

Add the prescribed jump to the innermost trace of the first exterior
cell. Eliminating all shared degrees of freedom gives a positive Schur
complement on the currents. Evaluate energy from the reconstructed
field to avoid subtracting large terms. On the potential side evaluate
both terms of the variational functional. An imperfect linear solve
then widens the interval while preserving the variational directions
in exact arithmetic.

## Integration and the exterior

Align cell edges with every charge break and material edge. The grid
expands by 2.25 away from corners. The tables give the divisor used for
the first cell relative to the shorter adjacent interval or one radius,
whichever is smaller. At the metal use the smallest such length in the
mesh. Both the cylindrical boundary and axial end planes have distance
parameter $F$ in metal radii. Use $F=32$ except where varied.

Use ten-point Gauss–Lobatto integration per dimension. Polynomial terms
are exact. Away from the axis a term $P(r)^2/r$ is a polynomial plus
$P(0)^2/r$. Lobatto **overestimates** the latter integral. To see this,
interpolate $1/r$ at the endpoints and doubly at the interior nodes.
The Hermite remainder has the sign of
$(r-r_0)(r-r_1)\prod_i (r-r_i)^2$ because the relevant even derivative
is positive. This is nonpositive throughout the cell. The interpolant
integrates exactly. On the axis every active numerator vanishes, so
the apparent singularity cancels and the limiting integrand is zero.

Consequently the numerical energy forms preserve both inequality
directions. This is an exact-arithmetic property. Floating-point
rounding, the independent spectral truncation and interpretation of the
physical geometry are outside the proof.

## Keeping the bare response

Let $B$ be the exact air energy matrix on the chosen charge space. Write
$T$ for the sheet load map and $K_\epsilon$ for potential stiffness.
The discrete lower matrix is $L_\epsilon=T^* K_\epsilon^{-1} T$.
The same trial space, geometry, quadrature and load map give

$$
K_1\preceq K_\epsilon\preceq\epsilon_{\max}K_1,\qquad
L_1/\epsilon_{\max}\preceq L_\epsilon\preceq L_1\preceq B .
$$

Define $A=B+L_\epsilon-L_1$. Then $B/\epsilon_{\max}\preceq A\preceq B$
and the air result is unchanged. This proof also works in a shared
reduced potential space. Independently clipping two kernels to different
charge supports destroys the common load map. Approximating the bare
kernel requires checking $B-L_1$ on the complete coupled space.

Let $U_\epsilon$ be the complementary upper matrix. For every nonzero
charge vector the relative discrepancy of $A$ against the exact
material energy is at most

$$
\max\left\{1-\lambda_{\min}(A,U_\epsilon),
           \lambda_{\max}(A,L_\epsilon)-1\right\}.
$$

These are generalized eigenvalues. The estimate follows by bounding
the denominator of the energy ratio from either side. The quantity
$\lambda_{\max}(U_\epsilon,L_\epsilon)-1$ bounds the relative width
of the two variational results themselves.

The [air calibration](control.py) integrates the ring Coulomb kernel

$$
g(z)=\frac{1}{\pi}\int_0^{\pi/2}
\frac{dt}{\sqrt{z^2+4\sin^2t}}.
$$

Use the trapezoidal overlap of each pair of constant-charge intervals
and evaluate the complete elliptic integral with its complementary
parameter near zero. Doubling the 48-point quadrature changed every
tested air energy by less than $1.1\times10^{-13}$ relative. The
uniform angular controls independently transform in $z$, match
$I_m,K_m$ solutions at both radii, then integrate against the squared
charge spectrum. The [Wronskian](https://dlmf.nist.gov/10.28.E2)
gives the air symbol $I_m(|p|)K_m(|p|)$. The cutoff is $|p|h=4096$.

## Transferring a sinusoidal current

[The rim study](spline.py) uses the actual Antsolve first trial
function at $L/\lambda=0.435$. Each piece has the form
$A+B\sin(\kappa t)+C(\cos(\kappa t)-1)$, with local coordinate $t$.
Use the cubic trace at the same four equidistant points per field cell
in both variational problems. This enforces the interpolated current's
charge exactly.

Let $\ell$ denote the cell length, $M=\kappa^4(|B|+|C|)$ and $\delta$
any nodal mismatch from sharing the trace or enforcing zero at a tip.
A cubic Taylor polynomial about the midpoint has a value remainder
bounded by $M(\ell/2)^4/24$ and a slope remainder bounded by
$M(\ell/2)^3/6$. The sum of maxima of the absolute derivatives of the
four unit-interval Lagrange functions is 29. Using 30 gives

$$
\|q-q_h\|_{\infty,\mathrm{cell}}
\le M(\ell/2)^3/6 + (30/\ell)(M(\ell/2)^4/24+\delta).
$$

Sum the squared bound times each cell length. To convert this to an
energy norm error, use the bare kernel as an upper bound. Over an
interval of length $s$ the largest row integral of $g$ is

$$
\frac{2}{\pi}\int_0^{\pi/2}
\operatorname{asinh}\left(\frac{s}{4\sin t}\right)dt
\le 1+\log(1+s/2)
$$

by $\sin t\ge 2t/\pi$ and $\operatorname{asinh}(x)\le\log(1+2x)$.
The Schur test therefore bounds the square root of the error energy by
$e=\sqrt{1+\log(1+s/2)}\|q-q_h\|_2$. Widen the interval to
$[(\max(0,\sqrt{L}-e))^2,(\sqrt{U}+e)^2]$ and divide by the squared
norm of the original charge as in the [old spline test](../../physics/jacket/energy.csv).

## Bends and coupled wires

The variational bounds and air subtraction use no cylindrical
symmetry. The meridian implementation does. For multiple conductors
use a common 3D potential grid and the full charge map. Include every
mutual block in $B$. For the upper check use flux elements normal to
the local facets, with a divergence constraint in each volume and
the physical charge jump on every sheet. A
[contravariant Piola map](https://sites.math.rutgers.edu/~falk/papers/vecquad.pdf)
preserves face fluxes on mapped cells. The quadrature proof above would
need replacing for general curved elements. The geometric error in a
faceted cylinder also needs its own study.

A shared trial space permits local refinement and projection. For
material derivatives at fixed geometry, solve $K_\epsilon V=T$ once.
Each stiffness change $dK$ contributes $-V^*dK V$ to the corrected
matrix. Shape changes also affect $T$ and the air matrix.

A sum of independently calibrated overlapping patches can subtract the
same air energy twice. Starting from separated jackets, compare the
full coupled electrostatic matrix against the
[angular pair solution](../../physics/jacket/pair.py), then reduce
spacing until neglected angular orders matter. A bend additionally
requires a specified physical cross section at each junction.
For time-harmonic radiation, test the resulting approximation against
a finite full-wave calculation. Static positivity alone cannot
guarantee the dynamic fields or accepted power.
