# Axial field calculation for the coaxial launch

All phasors use $e^{j\omega t}$ and peak amplitudes. Lengths in the
solvers are in metres. Use $x=2h/\lambda_0$ with rod height $h$,
$k=\pi x/h$, $\eta=376.73$ Ω and $c_0=299.8$ Mm/s to match the
[earlier numerical conventions](../delta/).

## Upper field and line

[Shen and MacPhie](https://doi.org/10.1029/96RS01733) treat this class
of coaxial junction by mode matching. Here [fixture.py](fixture.py)
matches line modes to the axial finite element field above the flange.
Only the rotationally symmetric TM field couples to the incident TEM
wave in these isotropic, axially symmetric fixtures. For
$Q=2\pi r H_\phi$ and test function $v$, in each upper region the weak
form outside the absorbing layer is

$$
\int \left(\epsilon_r^{-1}\nabla v\cdot\nabla Q-k^2 v Q\right)
\frac{dr\,dz}{r}
=\int_{\partial\Omega} v\,\epsilon_r^{-1}\partial_nQ\,\frac{dl}{r}.
$$

The axis has $Q=0$, and PEC faces have zero normal derivative.
Across dielectric boundaries match $Q$ and $\epsilon_r^{-1}\partial_nQ$
in a common direction. We use the [axial solver's cubic elements,
grading and absorbing layer](../../../antsolve/solvers/axial/_meridian.py)
and assemble the upper domain in SciPy. The mesh stays fixed through
each sweep, centred on $x=0.435$. Level 1 uses corner steps of 0.01
rod radius and nine absorbing cells, level 2 uses 0.0015 and twelve.

The coax below $z=0$ has pin radius $c$, wall radius $w$ and relative
permittivity $\epsilon_c$. Its radial inner product has weight $dr/r$.
Solve $K\phi_n=\chi_n^2 M\phi_n$ on the aperture with Neumann walls,
where $K$ uses products of radial derivatives and $M$ products of values.
Remove the constant mode analytically and normalize the remaining
eigenvectors under $M$. With $D=\log(w/c)$,

$$
I_0=D^{-1}\int_c^w Q(r,0)\frac{dr}{r},\quad
Z_c=\frac{\eta D}{2\pi\sqrt{\epsilon_c}},\quad
\beta=k\sqrt{\epsilon_c}.
$$

For a 1 V incident TEM wave proportional to $e^{-j\beta z}$,
the upper region's outward derivative at the mouth satisfies

$$
\epsilon_r^{-1}\partial_n Q
=\epsilon_c^{-1}\left[
 j\beta(2/Z_c-I_0)
 -\sum_{n>0} \sqrt{\chi_n^2-\beta^2}\,\phi_n
   \langle\phi_n,Q\rangle_M
 \right].
$$

The reflected TEM wave has $e^{j\beta z}$ dependence. Higher modes
decay into the cable and all discrete ones are retained. The calculation
rejects propagation of a higher mode. The independent cutoff check uses
the first root of
$J_0(\chi c)Y_0(\chi w)-Y_0(\chi c)J_0(\chi w)=0$.

The aperture reflection coefficient is $\Gamma=1-Z_c I_0$. For
[the image construction](https://doi.org/10.1029/2001RS002566) double
the TEM voltage and keep the current. Thus the equivalent dipole
admittance and accepted **monopole** power are

$$
Y=\frac{I_0}{2(1+\Gamma)},\qquad
P=\frac{1-|\Gamma|^2}{2Z_c}
 =\operatorname{Re}(Y)|1+\Gamma|^2 .
$$

The second equality checks terminal conventions. The independent
power check integrates [the far field](../../../antsolve/solvers/axial/_radiation.py)
of a vacuum contour enclosing the entire aperture and rod. Mirror this
exterior contour and halve the resulting full-sphere power.

### Three ways to read the same line

[Six controls](controls.csv) at $x=0.43$ mesh 25.4 mm of coax below
the flange, for the baseline, projecting pin and doubled wall, at both
mesh levels. A local matched boundary at the far end excites the TEM
wave. With $s=-z$, recover voltage in the interior from the radial
electric field using
$V(s)=\eta\int_c^w \partial_s Q\,dr/r\,/(2\pi j k\epsilon_c)$.
The TEM current is the weighted average as at the aperture. Translate
the reflection back from the interior or remote plane by multiplying
$(V-Z_c I)/(V+Z_c I)$ by $e^{+2j\beta s}$. At the mouth itself,
account for the incident wave's propagation from the remote terminal.
All three extractions are compared with the semi-infinite result.
Reporting the same wave at a positive distance into the cable applies
the inverse phase factor.

## Independent boundary integral calculation

[boundary.py](boundary.py) uses a Helmholtz Green function in each
homogeneous region and separate finite volumes in the coax. It shares
the physical model, symmetry and TEM definition. It has its own basis,
quadrature, aperture discretization and exact outgoing kernel. There is
no absorbing layer. The independent calculation covers the uniform
continuation, vacuum and bare controls.

Let $(r,z)$ be the target and $(s,w)$ the source on the meridian,
$\kappa$ the region wavenumber, $R$ the three-dimensional distance and
$n_s$ the radial component of the region's outward normal. Projecting
the vector Green identity for $H_\phi$ onto the target azimuthal
direction gives the order-one ring kernel and trace equation

$$
G=\int_0^{2\pi}\cos\phi\,\frac{e^{-j\kappa R}}{4\pi R}\,d\phi,\qquad
\sigma Q(r,z)=r\int
\left[G\partial_n Q-Q\left(\partial_nG+\frac{n_sG}{s}\right)\right]dl .
$$

Add each ring's image at $-w$ with the axial normal reversed.
The smooth-face jump coefficient $\sigma$ is one half on metal and
dielectric boundaries, and one on the aperture where the image doubles
the single layer. The two dielectric interface traces are $Q$ and
$\epsilon_r^{-1}\partial_nQ$, with normal directed into the air.
Use them on both the curved wall and the annular top face.

The singular static kernels use complete elliptic integrals with
complementary parameter
$[(r-s)^2+(w-z)^2]/[(r+s)^2+(w-z)^2]$.
Integrate the dynamic remainder with 14 angular Gauss points on the
half circle. Subtract the known static double layer acting on constant
$Q$. In the annulus this produces $\sigma$. In the exterior its value
in the signed right-hand side is

$$
\sigma-1+\frac12\left(
\frac{h-z}{\sqrt{r^2+(h-z)^2}}+
\frac{h+z}{\sqrt{r^2+(h+z)^2}}
\right).
$$

The extra term accounts for the axial line singularity of
$H_\phi=1/(2\pi r)$ beyond the flat cap and its image. The subtraction
matters. An early constant-panel vacuum trial at 2.133 GHz and $n=8$
gave $13.73+j2.49$ mS against $14.41+j2.23$ mS on the meridian.
A finer trial also exposed rounding at the elliptic singularity. The
complementary parameter avoids subtracting nearly equal numbers there.

Use $4n$ panels along the height and $n$ per radial face, graded as
$\sin^2(\pi u/2)$ for uniform $u$. Collocate at midpoints and locally
interpolate traces by quadratics. Split source quadrature at each
midpoint with eight Gauss points per half and a cubic change of variable
toward the split. Aperture panels use constant values, masses
$\log(r_{i+1}/r_i)$ and radial flux differences. Match outgoing line
modes from this separate discretization. The [recorded results](independent.csv)
double $n$ from 12 to 24.

## Numerical checks

[Screen](screen.csv) and [remaining sweep](curves.csv) give 16 points
per geometry. [Controls](controls.csv) include direct solutions at
interpolated crossings, off-grid points and explicit cable sections.
The [checker](check.py) reports these maxima over the saved cases.

| Comparison | Largest discrepancy |
| --- | ---: |
| Relative equation residual | 7.70 × 10⁻⁸ |
| Terminal power identity, relative | 7.8 × 10⁻¹⁶ |
| Hemisphere power vs accepted | 18.3 ppm |
| First higher cutoff vs Bessel root | 6.11 ppm |
| 20 paired mesh changes | 0.00030 mS |
| 19 direct vs interpolated admittances | 0.000050 mS |
| 26 estimated crossing corrections from direct B divided by local slope | 0.00000045 in x |
| Explicit cable at three planes vs mode boundary | 0.00000020 mS |
| Explicit cable incident amplitude and relative power | 1.8 × 10⁻⁹ |
| Integral vs meridian, n = 12 | 0.01325 mS |
| Integral vs meridian, n = 24 | 0.00131 mS |
| Transparent fictitious interface vs bare integral solve | 0.00092 mS |

These are comparisons on the tested inputs. They do not bound errors
from using the wrong physical fixture.

### External FDTD comparison

The [Ansys example](https://optics.synopsys.com/hc/en-us/articles/360042050134-Coaxial-fed-quarter-wavelength-monopole-antenna)
and [downloadable project](https://optics.synopsys.com/hc/en-us/article_attachments/360056050894)
give radii of 1.17 and 2.20 mm and a height of 31.25 mm. We used a
flat-ended PEC rod, air and an infinite PEC flange. The dimensions
imply 37.861 Ω against the article's 37.5 Ω. We inspected the project's
geometry settings without running the commercial solver.

The [first sweep](reference.csv) was still descending at 2.18 GHz.
The [extended sweep](extension.csv) brackets the minimum of reflection
magnitude. Cubic impedance interpolation yields 2.187469 GHz,
−38.10 dB and broadside directivity 5.1464 dBi. The article gives
2.133 GHz, approximately −38 dB and 5.172 dBi. Directivity clears
0.1 dB. Frequency misses the preset 2% check. This test uses the
reflection minimum, distinct from the coated dipole's B zero.
At 2.133 and 2.190 GHz the independent integral results at $n=24$
are within 0.00060 mS of the level 1 meridian. The [axial grid check](../grid/README.md)
is a separate diagnosis of the external discrepancy.

As a diagnostic, sample the interpolant on the part of the article's
301-point 1–3.5 GHz grid inside our sweep. Refer the result once to
37.861 Ω and once to 37.5 Ω. Both minima occur at 2.18333 GHz, six
grid steps above 2.13333 GHz. Translation on the lossless matched line
also leaves reflection magnitude unchanged. These simple reporting
differences cannot recover the published minimum.

## Bounding all reporting delays

Use the [same local cubic interpolation](../delta/curves.py) of complex
impedance as the earlier study. For the fixed planes, translate at the
solved frequencies before interpolation. For the continuous test use
the direct mouth response $Y=G+jB$ in mS. Write $m=500/Z_c$ and
$t=\tan(2\pi x\sqrt{2.3}\,d/203.2)$ for a distance $d$ in mm.
The predicted susceptance at that plane is

$$
B(d)=m\,\frac{mB(1-t^2)+(m^2-G^2-B^2)t}
{(m-Bt)^2+G^2t^2}.
$$

[report.py](report.py) divides each reading interval in $x$ and each
half-range in $d$ into 24 pieces per dimension. For each rectangle it
encloses both mouth ordinates throughout the abscissa range, allowing
0.05 mS plus a 0.001 mS secant remainder. Propagate these intervals
through the formula with the full range of $t$. In these rectangles
$G>0$, $B<0$, $|t|<1$ and the denominator stays positive. The bounds
in [planes.csv](planes.csv) include the continuous interior of each
piece. The vertical reading allowance is applied once to the observed
ordinate. The bounds are numerical enclosures for this interpolated
model, with no statistical interpretation.
