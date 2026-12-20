# Testing dielectric boundary currents in the 10 mm gap

[Comparisons](README.md) · [Cases](study.py) · [Data](results.csv)

## One quadrant of a cube

Use $e^{j\omega t}$, $k=6.283185308 f_{\rm MHz}/299.8$ rad/m and
$\eta=376.73$ Ω. The PEC wire lies on the $z$ axis between $z=\pm0.5$
m. The cube spans $0.01\le x\le1.01$ m and $|y|,|z|\le0.5$ m.
On the dielectric surface use $J=\hat n\times H$ and
$m=-\hat n\times E/\eta$, with outward normals and both currents in A/m.

[The basis](surface.py) uses tensor products of Legendre polynomials
on the rectangular panels. For current along $u$ on a $(u,v)$ panel,
take degrees $p$ in $u$ and $p-1$ in $v$. Interchange them for the
other component. Linear functions $(1\pm u)/2$ on the reference
interval set the edge traces. Each higher mode $P_n-P_{n-2}$ vanishes
at both ends, with derivative $(2n-1)P_{n-1}$. These preserve
[normal continuity and polynomial divergence](https://www.ticra.com/wp-content/uploads/2004/11/J%C3%B8rgensen_2004_IEEE_Transactions_on_Antennas_and_Propagation.pdf#page=2)
by sharing the outward flux with opposite signs at every seam, including
corners between faces.

Retain $y,z\ge0$ with four rectangular faces. Reflect the sources to the
other three quarters. Under reflection $R$ of $y$, transform $J$ by
$R$ and $m$ by $-R$. For reflection of $z$, reverse both signs because
the source itself reverses. Remove odd normal fluxes at the symmetry
planes. The quarter with $F=2n_y n_z + n_x(n_y+n_z)$ panels has
$4p^2 F$ unknowns across both currents after symmetry.

The graded mesh uses uniform samples in
$\log[(1+d/g)/(1-d/(1.1L))]$ for distance $d$ across an interval of
length $L$. For $x$, measure $d$ from the nearest face with $g=35$ mm.
For $y$, measure from the wire centerline with $g=10$ mm. The $z$ cuts
use a cosine rule to refine both the feed and tip. The `uniform` cases
use equal steps everywhere. The `local-y` family keeps the two equal
$x$ intervals and grades only $y$. Each of its $z$ grids has at most
two equal intervals on the positive half.

## What is shared with the volume calculation

Use the [same 6 × 6 bare impedance](../ilic/wire.py) $W$ and 1 V peak
drive vector $v_j=(-1)^j$, $j=0,\ldots,5$. The current on a ring is
assumed uniform and purely axial. The longitudinal functions are
$(1-u)P_j(2u-1)$ with $u=|z|/(0.5\ \mathrm m)$. The full coupled solve
retains all six wire currents. The surface computation has its own
mutual integration, dielectric equations, solution and power integration.

## Projecting the interaction

For relative permittivity $e$ define $G_e=e^{-jk\sqrt e R}/(4\pi R)$.
Use the tangential [PMCHWT equations](../boundary/README.md#how-the-solver-connects-to-metal)
on the quadrilateral current space. Write $V$ for the integral of
test and source vector dot products against $G_e$, $S$ for the integral
of the two surface divergences against $G_e$ and $K$ for the action of
$\nabla G_e\times$ on the source current. The interior and exterior
contributions have the form

$$
D_e=\eta
\begin{pmatrix}
jk(V-S/(k^2e)) & K\\
-K & jk(eV-S/k^2)
\end{pmatrix}.
$$

The same symbols indicate different test and source spaces by row and
column. Integrate over the reduced test area and all four source images.
For self interactions use the principal value after canceling the two
tangential jumps. The weak curl between currents on one flat face vanishes.

[The wire projection](model.py) gives $B$ by testing $E,\eta H$ from the
bare current functions on one quarter of the cube, using eight angular
points on each ring. Use the same weak vector and charge terms for $E$
and use the curl directly for $H$. With $Q=(D_1+D_{\epsilon_r})^{-1}B$
and $R=\operatorname{diag}(-I,+I)$, solve

$$
(W+4 B^T R Q)i=v,\qquad
q=Q i,\qquad
Y=v^Ti .
$$

The four equal reactions recover the full receiver. Do not conjugate.
The reported reciprocity defect measures roundoff after imposing the
transpose relation. The air case uses $2D_1$ and the same $B$. Keep
its residual in view. Every loading estimate subtracts the physical
bare admittance $v^TW^{-1}v$ from the raw loaded admittance.

## Integrating without singular samples

[The quadrature](gauss.py) uses a different contour from the
[volume integral](../ilic/method.md#gaussian-projection-of-the-dyadic-kernel)
for the same continued Yukawa identity. Writing $\kappa=k\sqrt{e}$,

$$
G_e=\frac1{2\pi^{3/2}}\int_{\mathcal C}
e^{-t^2R^2+\kappa^2/(4t^2)}\,dt .
$$

Go from zero up the imaginary axis to $j b$, clockwise around a quarter
circle to $b=\sqrt{\kappa/(2\sqrt{3})}$ and along the positive real ray.
This balances the largest real exponential factors for this unit cube.
The first two paths use $2N,3N$ Gauss points. Use $N$ points per factor
of two in $t$ on a log scale, then $N$ points in $1/t$ once $t$ exceeds
eight divided by the minimum of grid pitch and 9.5 mm.

Project each one-dimensional Gaussian, or its first derivative, on
the interval bases. At displacement $r=x-x'$ the overlap of longitudinal
degrees $p,q$ is a polynomial through degree $p+q+1$ between successive
endpoint differences. Find its Legendre coefficients by exact polynomial
integration. Integrate those polynomials against the Gaussian in $r$
with a separate rule. On the positive real ray clip the integration
range at $|tr|=7.8$. A face with fixed normal coordinate uses a point
mass in that dimension. Form tensor products only after these
projections, preserving the coincident surface limit.

At the default $N=10$, 32 interval nodes and eight azimuths, the
[tests](test_peak.py) include a separate direct quadrature of fields
from the source rings on the far face. For the `uniform-check` case
increase to 15, 48 and 16, changing the turn radius to $0.94b$.
The corresponding `integration` control on the middle graded grid uses
14, 40 and 16 and the same changed radius. Changes in loaded impedance
are under 0.000062 Ω in both controls.

## Radiation and local current

For a unit observation direction $s$ let $\tilde J,\tilde m$ be the
integrals of the two equivalent currents weighted by $e^{jks\cdot x}$.
[The power calculation](radiation.py) evaluates these using the
[exact moments](https://dlmf.nist.gov/10.54.E2) of each interval and
all four images. Add the phased wire current, including its circular
$J_0$ factor, to $\tilde J$. Integrate
$k^2\eta|\tilde J-s(s\cdot\tilde J)-s\times\tilde m|^2/(32\pi^2)$ over
the sphere with 18 polar and 36 azimuthal nodes. Compare with
$\operatorname{Re}Y/2$. The discrepancy also reflects any uncanceled
interior radiation in the equivalent-source representation.

For the [air strip check](strip.py) fix $i=W^{-1}v$. On the near face
the exact axial equivalent current is $-H_y$. Integrate this directly
with the physical ring field using 22 Gauss nodes across a half strip,
22 on each longitudinal panel split near the observation height, and
22 azimuths. Taking 14 of each changes the current ratio by less than
$10^{-8}$ in magnitude. Compare with the analytically integrated trace
of $q=(2D_1)^{-1}B i$. This checks the surface projection separately
from any feedback on the source.
