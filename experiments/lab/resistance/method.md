# Applying surface impedance to the distributed current

Work in metres with peak phasors $e^{j\omega t}$. Use
$Q=2\pi rH_\phi$, $F=2\pi jk/\eta$, $a=0.315$ mm, half length
$H=101.6$ mm and drive span $g=2$ mm.
The [meridian calculation](antenna.py) uses the
[earlier Maxwell elements and absorbing boundary](../../physics/jacket/maxwell.py).
Duplicate the metal traces on the open tube. For the solid rod
omit the conductor interior, retain the exterior of each end disk,
and drive the side of the rod only. The exposed end disk is a model
of the conductor shape. The voltage span does not model an actual
connector or a break in the metal.

## Field equation

For the solid rod let $Tq=Q(a^+,z)$ be the axial current.
On the open tube take the difference across the sheet instead.
Use $D(v)=g^{-1}\int_0^{g/2} Tv\,dz$. Define

$$
M_b(v,q)=\int_0^H (Tv)(Tq)\,dz,\qquad
M_t(v,q)=a\int_0^a v(r,H)Q(r,H)\frac{dr}{r}.
$$

The second term accounts for radial current on the flat face and is
absent on the open tube. Write $Z_b$ and $Z_t$ for surface impedances
in ohms and $z_b=Z_b/(2\pi a)$, $z_t=Z_t/(2\pi a)$ in Ω/m. On the rod
side impose $E_z=Z_b H_\phi$ plus the impressed field $-1/g$ in the
driven span. On the end face $E_r=-Z_t H_\phi$. With only the positive
half of the dipole in the calculation, the result is

$$
\int \left(\frac{\nabla v\cdot\nabla Q}{\epsilon_r}
             -k^2vQ\right)\frac{dr\,dz}{r}
+F(z_b M_b+z_t M_t)(v,q)=F D(v).
$$

The open-tube comparison uses the same impedance on the net sheet
current. This is a separate check on the influence of the hollow
geometry. The primary metal calculation uses the external surface
of the solid rod.

The terminal admittance is $Y=2D(q)$ at 1 V. By symmetry of the
complex matrix, differentiating its inverse at the perfectly conducting
solution $q_0$ gives

$$
\Delta Z_{\rm in} =
z_b\frac{2 M_b(q_0,q_0)}{Y_0^2}
+ z_t\frac{2 M_t(q_0,q_0)}{Y_0^2}+O(|z|^2).
$$

The product is unconjugated. For heat, use the actual lossy solution,

$$
P_{\rm metal}=\operatorname{Re}(z_b) M_b(q^*,q)
+\operatorname{Re}(z_t) M_t(q^*,q),\qquad
R_{\rm heat}=2P_{\rm metal}/|Y|^2.
$$

Mirror symmetry cancels the peak-phasor factor of one half. The
analogous dielectric integral is
$\operatorname{Im}(1/\epsilon_r)\int_{\rm jacket}|\nabla Q|^2
\,dr\,dz/(r\operatorname{Im} F)$.
A separate outward Poynting flux calculation averages vacuum
cylinders and planes before the absorbing layer. With smooth window
$w=1$ at the antenna and zero beyond the contours this evaluates
$\operatorname{Re}\int Q^*\nabla w\cdot\nabla Q\,dr\,dz/(r F)$.

## How much can the steel matter?

[The conductor calculation](materials.py) uses radial diffusion in
a locally straight, round wire. It neglects displacement current
inside the metal, axial variation over a skin depth and roughness.
Use $\gamma=\sqrt{j\omega\mu\sigma}$ with positive real part.
The axial electric field and azimuthal magnetic field in a homogeneous
layer are

$$
E=A I_0(\gamma r)+B K_0(\gamma r),\qquad
H=\frac{\sigma}{\gamma}\big[A I_1(\gamma r)-B K_1(\gamma r)\big].
$$

Use scaled modified Bessel functions to avoid overflow, a problem in
[two-layer conductor calculations](https://www.praiseworthyprize.org/jsm/index.php?journal=iree&op=view&page=article&path%5B%5D=14567).
The regular solution at the centre has $B=0$. Write
$g(r)=(\gamma/\sigma) I_0/I_1$ and
$h(r)=(\gamma/\sigma) K_0/K_1$ for copper, all functions evaluated at
$\gamma r$. Solid copper then has $Z_b=g(a)$. Use the local planar
impedance $\gamma/\sigma$ on the two end disks. Sharp edges and the
metal directly at an actual connector need separate modelling.

Let the copper surround a core of radius $c$ whose field ratio at its
outer boundary is $Z_c$. Match $E,H$ across the interface. The relative
amplitude of the second magnetic solution at $a$ is

$$
\rho=\frac{Z_c-g(c)}{Z_c+h(c)}
\underbrace{\frac{I_1(\gamma c)K_1(\gamma a)}
                  {I_1(\gamma a)K_1(\gamma c)}}_{d},
\qquad Z_b=\frac{g(a)+\rho h(a)}{1-\rho}.
$$

For any passive core $\operatorname{Re}Z_c\ge0$. Rewrite the first
factor as $1-(g(c)+h(c))/(Z_c+h(c))$. For $\operatorname{Re}h(c)>0$
this gives the bound

$$
|\rho|\le b=|d|\left(1+\frac{|g(c)+h(c)|}{\operatorname{Re}h(c)}\right),
\qquad
\left|\frac{Z_b}{g(a)}-1\right|
\le\frac{b|1+h(a)/g(a)|}{1-b},\quad b<1 .
$$

This permits an unknown frequency-dependent core impedance but
requires a continuous copper shell. It applies to the local radial
problem. The cap can expose the core at a cut end. Multiplying the
planar cap impedance by 100 as a separate stress test changes the
623.47 MHz admittance by only $1.6\times10^{-7}$ mS. This small scale
is a consequence of the simulated tip current and is below the
resolution of the absolute admittance.

## Checks

* Independently integrate the radial ratio $u=H/E$ from the axis,
  $u'=\sigma-u/r-j\omega\mu u^2$, starting with $u\sim\sigma r/2$.
  Keep $u$ continuous when changing layers. Bound the trial step by
  $1/|\gamma|$ to control entry into the skin. Across
  [nine numerical checks](metal.csv) the two impedance methods agree
  within $5.2\times10^{-13}$ relative. At the three tested frequencies
  the passive-core bound for 6% cladding is below 15 ppm.
* The [nominal mesh](sweep.csv) uses cubic fields, graded with an
  initial spacing of 12 µm and growth factor 2.5. At four
  [comparison points](refined.csv) reduce this to 7.68 µm and 2.2.
  The largest admittance change is 0.00040 mS. The change in the
  difference between copper and perfect metal is below 0.000006 mS.
  The open control differs from the
  [installed solver](../delta/base.csv) by at most 0.00012 mS at
  the 16 common frequencies.
* [Direct profile quadrature](antenna.py) checks the boundary
  matrices on three [current profiles](current.csv). Over the
  sweep and one extra near-resonance point, first order predicts
  the copper change in **complex impedance** within 0.084% and the
  heat resistance within 0.10%. The relative discrepancy in the power
  balance is below 8 ppm across the sweep, probes and refinement cases.
* Fit no physical parameters. Use [the previous local interpolation
  of complex impedance](../delta/curves.py) and keep the same 0.05 mS
  numerical allowance for graph boxes. At each predicted crossing,
  convert the [fine-grid residual B](crossings.csv) to a frequency
  using the slope of the interpolant. The largest equivalent
  discrepancy is 0.97 kHz. Those corrections differ by less than
  0.003 kHz between rod cases. This is repeatability with refinement,
  with no claim to know the historical resonance to kilohertz.
  Two direct checks at Jiao marker positions agree with interpolation
  within 0.00029 mS.
