# A field integral for a driven resonance

[Results](README.md) · [Protocol](protocol.md) · [Equations in Python](model.py)

The observable is a real frequency $F$ in MHz at which the input
admittance $Y=G+jB$ has $B=0$ with a descending slope. This definition
depends on the drive. All material changes keep the port, conductor,
exterior boundary and mesh fixed.

## The field and its normalization

Use $e^{+j\omega t}$, $k=\kappa F$, $\kappa=2\pi/299.8$ in
radians per metre per MHz, $\eta=376.73$ Ω and $c=2\pi jk/\eta$.
With the circular symmetry of this drive the unknown is
$Q=2\pi r H_\phi$. In a region of relative permittivity
$\epsilon$ the electric field follows from Ampère's law,

$$
E_r=-\frac{\partial_z Q}{c\epsilon r},\qquad
E_z=\frac{\partial_r Q}{c\epsilon r}.
$$

Solve on $r,z\geq 0$ with reflection symmetry at the midplane.
$Q$ vanishes on the axis. Independent interior and exterior traces
on the metal sheet meet at its open rim. Impose $E_z=-1/g$ V/m
across the central span of width $g=0.002$ m and zero elsewhere
on both faces. For a test function $v$, define

$$
d^T v = \frac1g\int_0^{g/2}(v_{\mathrm{out}}-v_{\mathrm{in}})\,dz,
\qquad
A q=c d,\qquad Y=2d^T q.
$$

Here $q$ is the vector of coefficients of $Q$. The factor of two in $Y$
accounts for the other arm. The peak voltage is 1 V. In weak form,

$$
A = K_{\mathrm{air}} + \sum_i (\nu_i-1) K_i - k^2 M,
\qquad \nu_i = 1/\epsilon_i.
$$

The air stiffness form integrates $\nabla v\cdot\nabla Q/r$
over the meridian and $M$ integrates $vQ/r$. Both include the
complex coordinate stretch in the exterior. $K_i$ collects the
stiffness on a box of the physical jacket. Its $z$ derivatives
give the radial electric contribution and its $r$ derivatives give
the axial one. All matrices are symmetric under ordinary transpose.

## Following a zero

Differentiate the linear system. With $d^T A^{-1}=q^T/c$ and
$A_{\epsilon_i}=-K_i/\epsilon_i^2$, the derivatives at fixed port are

$$
Y_{\epsilon_i}=\frac{2q^TK_iq}{c\epsilon_i^2}
=\frac{jk}{\eta}\int_{V_i}\mathbf E\cdot\mathbf E\,dV,
\qquad
Y_F=\frac{Y+4 k^2 q^TMq/c}{F}.
$$

The volume $V_i$ includes both arms and the full azimuth. The frequency
formula assumes nondispersive media and a fixed coordinate stretch.
The first formula explains the sign. $B_{\epsilon_i}$ depends on
$|\Re\mathbf E|^2-|\Im\mathbf E|^2$ integrated over the box.
For a check on field phase we also replace this difference with
the sum. Dividing the resulting positive bound by $|B_F|$ gives
`bound_flush` in [regions.csv](regions.csv).

At the crossing $F_\star$, differentiate $B(F_\star,\epsilon)=0$,

$$
f_i = \partial_{\epsilon_i} F_\star =
-\frac{\Im Y_{\epsilon_i}}{\Im Y_F},\qquad
g_i = \partial_{\epsilon_i} G_\star =
\Re Y_{\epsilon_i} + f_i\Re Y_F .
$$

Let $s=1-1/2.3$ and $\epsilon_i(t)=1/(1-st)$ for every box.
Use 17 nodes $t_n=(1-\cos(n\pi/16))/2$. Predict each next
zero from the previous derivatives and take Newton steps until
$|B/B_F|<10^{-5}$ MHz. Integrate $s\epsilon^2(f_i,g_i)$ in $t$
by Clenshaw–Curtis quadrature, and repeat the frequency integral
using every second node. Each spatial contribution describes this
specific path. Changing one region at a time would change the fields
seen by the others.

## A check using only the endpoint fields

Take any two solutions $L,R$ on the same grid. Multiply the equation
for $R$ by $q_L^T$, and subtract the equation for $L$ multiplied by
$q_R^T$. With $U_i=(\nu_{i,R}-\nu_{i,L})q_L^TK_iq_R$ denoting
a **bilinear** matrix element and $P=q_L^TMq_R$,

$$
\sum_i U_i - (k_R^2-k_L^2)P = (c_R Y_L-c_L Y_R)/2.
$$

At fixed frequency the admittance change is
$\Delta Y_i=-2 U_i/c$. This gives the complex entries of
[shoulders.csv](shoulders.csv) relative to the flush jacket.

At two zeros the right side is purely imaginary. Define
$D=\kappa(k_R+k_L)$. When $\Re P\ne0$, splitting real and imaginary
parts gives a finite decomposition,

$$
\Delta F_i=\frac{\Re U_i}{D\Re P},\qquad
\Delta G_i=\frac{G_L}{F_L}\Delta F_i
-\frac{2}{\Im c_L}\left(\Im U_i-D\Delta F_i\Im P\right).
$$

We record the small correction from nonzero final residuals
$(\Im c_R B_L-\Im c_L B_R)/(2D\Re P)$ separately for frequency.
The integrated derivative and this endpoint identity have to agree
on the totals. Their local allocations can differ. All products above
use ordinary transpose, including the two fields in the exterior.

## Numerical controls

[Assembly](model.py) uses the [earlier SciPy meridian elements](../../physics/jacket/maxwell.py)
and cubic tensor basis functions. This is a different numerical
implementation of the same PDE and source used in the
[Antsolve study](../delta/). Both are subject to the same physical
assumptions. Every jacket interface and box boundary lies on grid edges.
Assembly uses seven Gauss nodes per dimension per element. The local
field products use a separate ten-node rule.

| Grid | Unknowns | Near-interface target | Growth factor | Air step target | Absorbing cells per axis |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 34,176 | 12 µm | 2.70 | λ₀/10 | 9 |
| 2 | 77,190 | 3 µm | 2.25 | λ₀/14 | 13 |

The common reference wavelength λ₀ is 203.2 mm divided by 0.435.
Beyond the jacket the first grid uses 0.45 λ₀ of air and a cubic
stretch of width 0.55 λ₀ reaching imaginary displacement −1.2 λ₀.
Grid 2 multiplies all three exterior distances by 1.2.
Grid 2 repeats the air, flush, air film, both central removals and
the 1, 4 and 8 mm tip crossings. It checks the finite decompositions
at the endpoints. The 17-state integration uses grid 1.

[tracking.csv](tracking.csv) gives frequency derivatives per MHz and
material derivatives per unit relative permittivity. Admittances are
in mS. [slopes.csv](slopes.csv) compares both parts of the complex
derivative at the nominal zero against centred differences at
±0.02 MHz or ±0.002 relative permittivity. Local perturbations apply
only to the selected region on both arms. All others stay at 2.3.

In [shifts.csv](shifts.csv), `linear_MHz` and `inverse_MHz` use the
starting state with $f_i\Delta\epsilon_i$ or
$-f_i\epsilon_{i,L}^2\Delta\nu_i$ respectively. The field ratios use
the square root of the ratio of volume integrals of squared magnitude
over exactly the changed region at each state's own zero. They concern
the radial component alone. The residual column is the Euclidean
norm of the linear-system residual divided by the norm of its right
side, taking the larger value where two solves are compared.
