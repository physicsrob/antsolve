# A wire beside a dielectric cube on a graded mesh

## Eliminate the wire first

The coordinates in metres are $x\in[0.01,1.01]$ and $y,z\in[-0.5,0.5]$.
The straight wire lies on the $z$ axis. Use peak $e^{j\omega t}$ phasors,
$k=6.283185308 f_{\rm MHz}/299.8$ and $\eta=376.73$ Ω. Let $W$ be
the [wire Galerkin matrix](../../galerkin/reference.md), $i$ the wire
current coefficients, $v$ the drive projection for one volt and $e$
the total field in an orthonormal volume basis. The columns of $C$ are
projections of the electric fields of unit wire basis currents. Set
$\chi=\epsilon_r-1$, $s=jk/\eta$. The coupled equations are

$$
Wi-s\chi C^T e=v,\qquad e=Ci+\chi G e,\qquad Y=v^Ti .
$$

$G$ projects $(k^2I+\nabla\nabla)g$ with $g=e^{-jkr}/(4\pi r)$.
Electric polarization currents have coefficients $s\chi e$.
Reciprocity thus needs a transpose **without conjugation**. With
$i_0=W^{-1}v$ and $e_0=Ci_0$, [solve.py](solve.py) uses

$$
[I-\chi (G+s C W^{-1}C^T)]e=e_0,\qquad
i=i_0+s\chi W^{-1}C^Te.
$$

This includes repeated scattering and redistribution of the wire current.
The exact discrete loading satisfies $\Delta Y=s\chi e_0^Te$.
On inversion $\Delta Z=-Z_0 Z\Delta Y$, and at zero contrast
$\partial_\chi Z=-s Z_0^2 e_0^T e_0$, the
[bare-field integral](../cube/) with these projections. At a large
$|Z|$, an admittance error of only a few µS can appear as tens of ohms.

## Wire and port

Use an open circular PEC tube of radius 0.5 mm and half-length $L=0.5$ m,
retaining axially directed current uniform around each ring. The dielectric
breaks the rotational symmetry. This restriction on induced currents is
a modeling assumption. Neither port removes any metal.

* For the lumped surrogate with degree $p$, write $u=|z|/L$ and use
  $f_m(u)=(1-u)P_m(2u-1)$ for $m=0,\ldots,p-1$, with $P_m$ Legendre
  polynomials. A point generator at zero has $v_m=(-1)^m$, so the port
  current is $I(0)$. Keep this point drive in the finite polynomial space.
* For the distributed controls use the [open-tube modes](../../galerkin/reference.md#formulation)
  $\cos(n\arcsin(z/L))$ for odd positive $n$ with an applied field of
  $1/w$ V/m over the middle width $w$. The current is its spatial average
  over that interval.

For the polynomial arms, use the [Legendre transform](https://dlmf.nist.gov/10.54.E2)
and its derivative. With $s=q/2$, the even Fourier transform at
dimensionless wavenumber $q$ is

$$
F_m(q)=2\int_0^1 f_m(u)\cos(qu)\,du
=\operatorname{Re}\left[e^{js}j^m\big(j_m(s)+j j_m'(s)\big)\right].
$$

Here $j_m$ is a spherical Bessel function. Put $\kappa=kL$, let
$\rho$ be radius divided by $L$, and use the
[ring-to-ring transform](../../galerkin/reference.md#spectral-kernel)
$g_{\rm ring}(q)$. The exact trial and test transforms give

$$
W=\frac{j\eta}{\pi\kappa}\int_0^\infty
FF^T(\kappa^2-q^2)g_{\rm ring}(q)\,dq .
$$

Two integrations by parts give $F \sim 2(a\cos q-b)/q^2$,
$a_m=f'_m(1)=-1$, $b_m=f'_m(0)=-(1+m(m+1))(-1)^m$.
With $g_{\rm ring}\sim 1/(4\pi\rho q)$ the leading nonoscillatory
tail above $Q$ adds $-(bb^T+aa^T/2)/(2\pi\rho Q^2)$ to the integral.
The projected controls replace these exact arm functions by finite
expansions in the tube modes, using orthogonal projection in
$\theta=\arcsin(z/L)$ for both source and test.

[wire.py](wire.py) uses the [ring transform](../cube/README.md#independent-integration-and-checks)
for each mode in $C$. Integrate in $x,y$ by Gauss quadrature and in $z$
by the analytic plane-wave moments of the two local Legendre functions.
For width $h$, midpoint $c$ and longitudinal wavenumber $q$, these are
$\sqrt h e^{jqc}(j_0(qh/2),j\sqrt3\,j_1(qh/2))$, using spherical Bessel
functions. The high spatial frequencies decay across the clearance.
Drop evanescent terms after 27 decay lengths. Use the same $C$ in both
directions.

## Graded volume basis

Use the full $x$ interval and only $y,z>0$. Reflection in $y$ maps
$(E_x,E_y,E_z)$ to $(E_x,-E_y,E_z)$. Reflection in $z$ maps it to
$(-E_x,-E_y,E_z)$. Each normalized basis on the reduced grid stands
for half the corresponding signed sum on the four images.
This multiplies the projected incident field by two.

With $m$ intervals per reduced coordinate, cluster $x,y$ towards
the wire using equally spaced values of
$\log[(1+d/g)/(1-d/(1.25D))]$ where $0\le d\le D$ is distance from the
near boundary, $D$ the reduced interval length and $g=0.01$ m held fixed when translating the mesh.
Use a cosine map in $z$ near the drive and the end. Each component on
each box gets the eight products of a normalized constant and a normalized
linear function in each coordinate, discontinuous across boxes.
The total number of volume unknowns is $24m^3$.

## Gaussian projection of the dyadic kernel

[gaussian.py](gaussian.py) works with a sum of products of one-dimensional
matrices. Start with a decaying kernel $e^{-\lambda r}/(4\pi r)$ and
$\lambda>0$. Substitution in the [integral for $K_{-1/2}$](https://dlmf.nist.gov/10.32.E10)
and its [elementary value](https://dlmf.nist.gov/10.39.E2) gives a
Gaussian integral. Continue $\lambda$ to $+jk$ by turning the contour
near zero through the same angle so the reciprocal-square term still
decays. The positive real end stays fixed. Then

$$
g(r)=\frac{1}{2\pi^{3/2}}\int_{\cal C}
      \exp\left(-t^2r^2+\frac{k^2}{4t^2}\right)\,dt .
$$

For this metre cube let $a=\pi/4$ and $b=\sqrt{k/(2\sqrt3)}$.
Travel from $0$ to $j b e^{-a}$ on the imaginary axis, along
$t=b\exp(ja+(1-j)s)$ for $-a\le s\le a$, then from $be^a$ to
positive real infinity. The imaginary portion uses Gauss–Laguerre
in the shifted inverse-square variable. Use Gauss–Legendre on the
spiral, real log panels and the last interval in $1/t$. The tail starts
at $7/h_{\min}$, with $h_{\min}$ the smallest box width.

For each $t$, one-dimensional pair matrices $A,B,D$ project
$\exp(-t^2r^2)$, its first and its second derivatives with
$r=x-x'$. Integrate the polynomial product on the overlap at fixed $r$
exactly. Gauss integration in $r$ splits at every overlap knot.
The $xx$ entry of the dyadic is $(k^2 A_x+D_x)A_yA_z$ in tensor product
notation, and $xy$ is $B_x B_y A_z$. Form the other entries by
permutation. Doing this projection **before** integrating in $t$
retains the distributional self term. At large real $t$ a diagonal
second derivative can contribute a constant from the cusp in the
overlap, while each undifferentiated factor falls as $1/t$.
Omitting this tail would corrupt the self interaction.
The independent [uniform pulse calculation](../volume/method.md) uses
distributional derivatives of the overlap instead.

## Checks

[test_ilic.py](test_ilic.py) compares this uniform restriction to the
FFT kernel, checks exact subdivision of a trilinear field on graded cells
and transpose reciprocity, and compares $C$ against direct spatial
integration of fields radiated by physical rings. It also differences the
loaded solution at $\chi=0$ and checks power for both real and lossy media.

[radiation.py](radiation.py) sums the phased wire and induced-volume
current moments into $M(\hat r)$. Integrate
$k^2\eta |M-\hat r(\hat r\cdot M)|^2/(32\pi^2)$ over solid angle,
with both sources present before squaring. Add material loss
$-k\operatorname{Im}(\chi)\|e\|^2/(2\eta)$ and compare with
$\operatorname{Re}(Y)/2$ for the one-volt peak drive. This tests energy
and the sign of the coupling. It cannot establish mesh convergence.

## Numerical settings

In [loaded.csv](loaded.csv) use the polynomial transforms directly for
the point drives, with $Q=32768$ for the self impedance. For distributed
drives use 256 odd wire modes through a dimensionless quadrature cutoff
of 8,192 for $W$ and the first 80 modes for $C$.
The wire space stays fixed during volume refinement. Use order 10 in
each transverse coordinate and 12 per high-frequency spectral panel
for $C$. Use 26 points per overlap interval, 8 on the imaginary
portion, 24 on the spiral, 8 per real log panel and 4 for the tail.
The relative GMRES residual tolerance is $10^{-8}$. Use 20 angular nodes
in each coordinate on the reduced radiation sphere.

[controls.csv](controls.csv) tests level 6 at 265.67 MHz.

| Control | Calculation |
| --- | --- |
| basis256 | Represent p6 on the same 256 modes used for the distributed drives |
| basis512 | Increase that projection to 512 modes and cutoff 16,384 for $W$ |
| projection | In basis256 use 128 modes, orders 14 and 16, and 36 decay lengths for $C$ |
| volume | In basis256 use orders 11, 33 and 11 for the three main contour parts, residual tolerance $10^{-11}$ |
| clearance | In basis256 translate the fixed grid 0.5 mm further from the axis |
| direct | Use direct polynomial transforms with $Q=65536$, the higher quadrature orders, 36 decay lengths and tighter residual tolerance |

[slopes.csv](slopes.csv) uses the same 512-mode wire as the corresponding
rows in [the bare reference](../cube/ilic.csv) at 275 MHz. Compare at both
drive widths and test the effect of retaining 80 or 128 modes in $C$.
The opposite choice of sign of the cube's $x$ coordinate between the two
calculations is a rigid reflection. No VIE solve enters this check.
