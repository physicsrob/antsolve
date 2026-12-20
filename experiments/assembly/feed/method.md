# A volume source with its own work

## Current continuity at the disks

Use peak phasors with $e^{j\omega t}$. Lengths here are in millimetres,
$k=2\pi\,285\cdot10^6/(299.8\cdot10^9)$ rad/mm and $\eta=376.73$ Ω.
Two closed PEC rods extend from $z=\pm1$ to $z=\pm250$ at radius 1.
In the 2 mm gap a basis source of radius $b$ has unit axial current

$$
J_z^{(b)}=\frac{1}{\pi b^2}\mathbf1_{r<b}\mathbf1_{|z|<1}.
$$

Its divergence is supported on the two disks. Integrating around a circle
leaves $+2r/b^2$ per unit radius on the lower disk and $-2r/b^2$ on the
upper one. Each term stops at its own $b$. All three corresponding circles
are [mesh vertices](geometry.py). A meridional surface current has flux
$q=2\pi r J_t$ in amperes, continuous around corners and zero at the rod
poles. A quadratic $q$ gives a linear derivative, so its divergence
can cancel the terminal source density exactly within the basis.
The applied current fixes opposite net charges on the rods. Their
distribution follows from the field solution.

For each applied current, measure
$V_b=-\int E_z J_z^{(b)}\,d^3x$ with the **total** field. The complex
source work at the driven port is $V_b I_b^*/2$. We compute the entire
three-by-three impedance matrix on the common geometry, including work
of each distribution against the other two. These are alternative and
overlapping impressed currents, not three accessible hardware ports.

## Three-dimensional Green function

The [integral equations](operators.py) use the outgoing kernel
$G=e^{-jkR}/(4\pi R)$ in unbounded space. For two electric currents the
reaction is $j\eta k\iint G\,\mathbf J_t\cdot\mathbf J_s$ minus
$j\eta/k$ times the same integral of the two divergences. The volume
source contributes to both integrals. Its vector potential couples to
axial conductor currents, while the radial disk currents couple to it
through charge. For two source cylinders the vector integral reduces to

$$
\frac{1}{\pi^2 b^2 c^2}\int_0^{b+c} r A_{bc}(r)
\int_0^g (g-z)\frac{e^{-jk\sqrt{r^2+z^2}}}{\sqrt{r^2+z^2}}\,dz\,dr.
$$

$A_{bc}$ is the overlap area of two disks with center separation $r$.
We split at $|b-c|$ and collapse the integration square toward
$r=z=0$. The [local tests](test_kernel.py) include an independent static
axial integral and the low-frequency radiating term.

Rotational symmetry leaves the angular mean of $G$ and its first cosine
moment. For nearby rings the [kernel](kernel.py) integrates the static
singular terms by complete elliptic integrals. With $R^2=A-B\cos\phi$,
a recurrence for $\langle R^p\rangle$ integrates the remaining short
Taylor series and its gradient. Far pairs use paired azimuthal samples.
The [shorted coax study](../../physics/attachment/cavity.py) supplies
the two-panel changes of variables at coincident panels and shared ends.

## Collar and observables

On the rectangular collar meridian add linear, discontinuous azimuthal
magnetic fluxes $m=2\pi r M_\phi/\eta$ with zero surface divergence.
Use the [transmission equations](../../../research/physics/joint.md) for
both fields. The magnetic vector block carries a factor $\epsilon_r$,
and the electric charge block carries $1/\epsilon_r$. The mixed blocks
are opposite transposes, with $\eta\,\nabla G\times$ acting on the
scaled magnetic source. Sum the exterior and interior tests on the
collar only.

The [radiation integral](solve.py) uses the analytic azimuthal transform
of all currents, including $2J_1(x)/x$ for each source cross section.
We compute absorption both from the interior reaction and from inward
Poynting flux $\eta\int\operatorname{Re}(m q^*)/(4\pi r)\,ds$.
Test the radiation and
loss matrices against $(Z+Z^\dagger)/4$.

For the [off-axis cubes](cube.py), evaluate Cartesian volume quadrature
in the field of the bare driven rods. The first admittance variation is
$j k\int\mathbf E\cdot\mathbf E\,d^3x/(\eta V^2)$ with **no conjugation**.
The $x$ slope replaces the volume integral by the difference on opposite
faces. This is exact to first order in susceptibility. A finite
off-axis scatterer would excite additional azimuthal modes.

## Why one combination cannot radiate

A source mixture has a useful exact control. Write
$\gamma_b=2J_1(kb)/(kb)$. Choose coefficients satisfying
$\sum_b\gamma_b I_b=0$. In the air cylinder of radius $B=\max b$ between
the disks, solve for a regular $z$-independent axial electric field $e(r)$
with $e(B)=0$,

$$
(r e')'+k^2 r e = j\eta k r\sum_b I_b J_z^{(b)} .
$$

Multiply by $J_0(kr)$ and subtract its homogeneous equation times $e$.
The boundary term gives
$B J_0(kB)e'(B)=j\eta k\sum_b\gamma_b I_b/(2\pi)=0$.
Below the first zero of $J_0$, the magnetic field
$e'(B)/(j\eta k)$ vanishes as well. Continue by zero outside. The end
disks impose zero tangential electric field and can support the return
currents. Thus this source combination delivers no power to the exterior.

For any reciprocal external load, the difference of the loaded and
bare impedance matrices must therefore have the form
$\Delta Z_{bc}=C\,\gamma_b\gamma_c$. This argument only needs the empty
gap cylinder and conducting disks locally. It also explains why
$\Delta Y_b=-\Delta Z_{bb}/(Z_{\mathrm{air},bb}Z_{\mathrm{load},bb})$
retains a dependence on the reactive work inside the gap. The
[meridian calculation](../../physics/feed/method.md#source-radius-reduction)
derives that internal work separately. Its reduction is a check here.
The surface calculation integrates the impressed volume current directly.

We can go further and predict the complete complex voltage vector
for either of the two independent current mixtures satisfying the null.
Define $P_b(r)=(s/b)^2\,2J_1(ks)/(ks)$ where $s=\min(r,b)$.
The preceding radial identity at variable $r$ gives
$rJ_0^2(e/J_0)'=j\eta k\sum_c P_c I_c/(2\pi)$. Integrating the work
against each test source by parts and using $e(B)=0$ gives

$$
V_b=\frac{j\eta k g}{2\pi}\int_0^B
\frac{P_b(r)\sum_c P_c(r)I_c}{r J_0(kr)^2}\,dr.
$$

The [replay](compare.py) evaluates this one-dimensional integral separately.
It tests the absolute reactive work that a radiation balance cannot see.

## Differentiating the source radius

The metal stays fixed while the prescribed current changes. For a unit
source, write $V_{\rm edge}$ for the voltage integrated along the side
of its cylinder and averaged around the circumference. Differentiating
the area average contributes $2(V_{\rm edge}-Z)/b$. Reciprocity gives
the same contribution from differentiating the excitation, so

$$
Z'(b)=4(V_{\rm edge}-Z)/b.
$$

Inside $r<b$, average $E_z$ through the gap and around the axis. The
normal derivative at each end disk vanishes on the gap side by the PEC
condition and zero volume divergence inside. The regular solution of
the same radial equation used above is

$$
\overline{E_z}(r)=A J_0(kr)+j\eta/(\pi k b^2).
$$

The disk average of $J_0$ is $\gamma_b$ and the value on the edge is
$J_0(kb)$. Eliminate $A$ using $Z=-g\langle\overline{E_z}\rangle_{\rm disk}$.
Since $J_0(kb)-\gamma_b=-J_2(kb)$, the result can be evaluated without
subtracting two nearly equal numbers,

$$
\boxed{Z'(b)=-\frac{4J_2(kb)}{b\,\gamma_b}
\left(Z(b)+\frac{j\eta g}{\pi k b^2}\right).}
$$

Apply this separately to the bare and loaded impedances to get
$\Delta Y'=Z'_{\rm bare}/Z_{\rm bare}^2-Z'_{\rm loaded}/Z_{\rm loaded}^2$.
At small $kb$ the dominant term of $Z'$ is $-j\eta k g/(2\pi b)$.
The [check](compare.py) integrates the full derivative from 0.25 mm
to both larger radii by fourth-order Runge–Kutta with 64 steps per
interval. Only the starting impedance comes from the surface solve.
This identity does not describe moving a conductor or changing the gap.
