# Reproducing the crossing calculation

All currents point along increasing $z$ unless specified. Use SI, peak
$e^{j\omega t}$ phasors, $k=2\pi f/(299.8\ {\rm Mm/s})$, $\eta=376.73\ \Omega$
and $e=\epsilon_r-j\sigma\eta/k$. The lower half-space has $e=13-j12.839672$
at 7 MHz. The same relative permittivity includes conduction everywhere.
A second shunt conductance would double count it.

## Separated wires

In [transmission.py](transmission.py), $u$ is horizontal wavenumber divided
by $k$, $\mu=\sqrt{1-u^2}$ and $v=\sqrt{e-u^2}$ with negative imaginary
part for decaying waves. Let $h$ be a horizontal unit vector,
$b=\hat z\times h$, and $p_\pm(w)=\pm wh-u\hat z$. The TM vectors here
are **unnormalized**. With $\pm$ the direction of propagation across the
plane, the transmitted negative electric field per ampere-metre has dyad

$$
\frac{\eta k^2}{4\pi}\int_0^\infty u\,du\left\langle
e^{-jk(uh\cdot\Delta\rho+\mu z_a+v|z_b|)}
\left(\frac{2bb^T}{\mu+v}+
\frac{2p_\pm(w_t)p_\pm(w_s)^T}{e\mu+v}\right)
\right\rangle_{\phi}.
$$

The subscripts $s,t$ denote source and test, with $w=\mu$ in air,
$w=v$ below. The brackets mean an **average** over a full turn.
Use $z_a>0$ and $z_b<0$. Interchanging test and source reverses both the
sign of the propagation direction and the azimuth of the corresponding
ray. Reciprocity therefore uses the transpose without conjugation.

The analytical transforms of $1,\sin(kt),\cos(kt)-1$ follow the
[existing wire study](../../solvers/default/spectrum.md). Use a deformed path
$\mu=1-jt$, $0\le t\le48$, eight panels, order 14 and 128 azimuths.
The independent spatial calculation projects a point dipole onto the
incident transverse plane. It matches tangential components using
admittances $w$ for TE and $e_i/w$ for TM in medium $i$. The electric
transmission coefficient for a *tangential* component is $2Y_s/(Y_s+Y_o)$
with $o$ the opposite medium. This also supplies the reflected field,
adding the homogeneous dipole analytically. Compare the Fresnel treatment
of [Cho and Cai, §3](https://arxiv.org/pdf/1610.04479#page=5), allowing
for their opposite time convention.

For the spatial test, integrate ten nodes per segment and use $J_0,J_1,J_2$
to integrate the three nonnegative angular orders exactly, including their
negative counterparts. Use real $\mu$ then $\mu=-jy$ with separate panels
around grazing incidence. Split the lossless soil branch at $y=\sqrt{e-1}$
and continue in its square-root coordinate. The lossy quadrature also
splits at the corresponding real-part value. The last evanescent coordinate
is 64. These choices suit the two separated segments in this study.
They do not handle a wire ending at zero clearance.

## Independent capped-cylinder reference

In [cylinder.py](cylinder.py), the unknown is $U=2\pi r H_\phi$ in
amperes. On the cylindrical PEC surface $U$ is axial metal current. Put
$Y_i=jk e_i/\eta$. Maxwell's equations give
$E_r=-U_z/(2\pi rY_i)$ and $E_z=U_r/(2\pi rY_i)$.
For test function $V$, the meridional weak equation is

$$
\int_{\rm exterior}
\frac{\nabla U\cdot\nabla V/e_i-k^2UV}{r}\,dr\,dz
=\frac{2\pi jk}{\eta}\,\overline V_{\rm port}.
$$

The overbar here is the **spatial mean** on the drive. Impose
$E_z=-1/W$ on the side over width $W$ and zero tangential field on the
remaining side and both flat caps. This gives the positive right-hand
side with the exterior domain's inward radial boundary normal.
Use continuous tensor-product quadratic elements with free slopes across
the interface, polynomials in $r^2$ next to the axis and $U(0,z)=0$.
Density $d$ starts the near mesh at $5/d$ mm, grows panel widths by
$1+0.65/d$ and targets $2.5/d$ m far away. Fit the two rims, two feed
edges and interface exactly.

The physical box extends to radius and height 32 m and depth 24 m.
Outside, apply a [cylindrical PML](https://cpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/8508/files/2021/01/cylsphpml.pdf)
of thickness 48 m above and radially, 24 m below. For distance $x$ signed
outward along a coordinate beyond a box face, shift that coordinate by
$-j4.5x^3/(3L^2)$ with layer thickness $L$. Transform the radial coordinate
in the weight as well as both Jacobians. Use zero values at the truncation.

Write $A U=c b$ with $c=2\pi jk/\eta$ and $b$ the mean-current weights.
The impedance is $Z=1/(b^T U)$. Remap the soil cells above and below
the lower cap affinely for changes to burial length $\ell$. Mass scales
with cell height and axial stiffness inversely. This gives
$dZ/d\ell=Z^2 U^T A' U/c$ on fixed topology. Neither factor is conjugated.

## Open tube with a shared endpoint

In [tube.py](tube.py), a continuous piecewise quadratic axial current
vanishes at both open rims. Write each half in the outward coordinate
$x=|z|$, with common interface trace $C=I(0)$. Each homogeneous reaction
has kernel $jk\eta G_i$ multiplying $I_t I_s-I_t'I_s'/(k^2e_i)$ for
the two functions. Average $G_i=\exp(-jk\sqrt{e_i}R)/(4\pi R)$ over the
actual ring separation $R$, evaluating the static part by the complete
elliptic integral. At axial separation $s$, its value is

$$
\frac{2}{4\pi^2\sqrt{s^2+4a^2}}
K\left(\frac{4a^2}{s^2+4a^2}\right)
$$

where $K$ uses the parameter convention. Integrate the polynomial
overlap at fixed $s$ exactly, then map $s$ quartically at contact.

For each half $i$, write $F_i=\int I_i(x)\exp(-jkw_i x)\,dx$,
$D=e\mu+v$, $r_a=(e\mu-v)/D$ and $r_b=-r_a$. The remaining quadratic
reaction is the integral with measure
$\eta k^2 u J_0^2(kau)\,du/(4\pi)$ of

$$
\sum_i \left[
\frac{r_i u^2}{e_i w_i}F_i^2
+\frac{C^2}{k^2e_iw_i}
-\frac{2j C F_i}{k e_i}\right]
+\frac{4u^2}{D} F_a F_b .
$$

The two trace terms follow by zero-extending each half before taking
its derivative. The endpoint delta has coefficient $C$ and the interior
derivative transform is $-C+jkw_iF_i$. Expanding the bilinear form
retains the endpoint terms **once**. Dropping them leaves an artificial
ring charge. With $d_i=I'_i(0)$ in the *outward* coordinates, the leading
large-$u$ integrand after cancellation, including the measure, is

$$
\frac{j\eta J_0^2(kau)}{4\pi k^2 u^2}
\left[2k^2 C^2+
\frac{e-1}{e+1}(d_a^2-d_b^2/e)+\frac{4d_a d_b}{1+e}\right].
$$

Restore this tail using [DLMF 10.17.3](https://dlmf.nist.gov/10.17.E3)
through the first oscillatory correction. Resolve one $J_0^2$ period
per panel up to $\sqrt{u^2-1}=N\pi/(ka)$, varying $N$ separately.
In the stake table, order is the number of Gauss points per panel or
element and periods is the tube assembly value of $N$. The independent
flux integral in that table uses $N=32$ with a separate tail correction.
The matched-medium test compares to a single unsplit homogeneous
calculation restricted to zero exterior rim current. The local slope
constraints use a complex symmetric Lagrange multiplier elimination.

## Power on an unbounded interface

For the capped model use surface currents $\hat n\times H$ and
$-\hat n\times E$ with normal outward from metal. The second is present
only on the drive. Include radial currents on both caps. For the open
tube use its axial sheet current alone. [radiation.py](radiation.py)
computes the upper far field from these sources, with the direct and
reflected air terms and the upward transmitted soil term. Integrate
$\pi|r E_\theta|^2/\eta$ over $0\le\mu\le1$.

Let $A,B$ denote the incident TM current projections from air and soil
at the plane. For the tube these are $-uJ_0(kau)F_a$ and $-uJ_0(kau)F_b$.
For the capped problem include the cap and drive terms too. Define

$$
E=\frac{2(vA-\mu B)}{D},\qquad H=\frac{2(eA+B)}{D}.
$$

The [Hankel Parseval relation](https://www.cfm.brown.edu/people/dobrush/am36/Mathematica/ch3/hankel.html)
for the radial electric and azimuthal magnetic fields yields the total
downward power $\eta k^2\int u\operatorname{Re}(E H^*)\,du/(16\pi)$.
Here the conjugate is essential. Cap and drive terms decay exponentially
at high horizontal wavenumber. Continuity of the side current cancels
the leading electric term. With both slopes now along **increasing** $z$,
the leading tail is

$$
\frac{\eta}{4\pi k}\operatorname{Im}
\left(\frac{I'_a+I'_b}{1+e} I(0)^*\right)
\int_U^\infty J_0^2(kau)\frac{du}{u}.
$$

Use $[1+\cos(2q)/(2q)]/(\pi q)$ for the last integral with $q=kaU$.
Without $B$, the leading flux instead scales as $J_0^2(kau)$ and
diverges logarithmically in lossy soil. The separate finite-element
volume integration excludes the metal and PML. For each physical box,
its omitted loss is estimated as whole-plane input less finite disk
input plus outward soil-box flux. This uses conservation in the exterior
soil. It does not independently integrate heating out to infinity.
