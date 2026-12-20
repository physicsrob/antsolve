# Two ways to move a dielectric interface

[Results](README.md) · [Three-dimensional volume operator](../volume/method.md)

## Independent radial solution

Use peak phasors with $e^{j\omega t}$, $k=2\pi f_{\rm MHz}/299.8$ rad/m,
$\eta=376.73$ Ω and $h_n^{(2)}$ for outgoing waves in air. For the
[layer matching construction](https://www.fisica.unam.mx/grupos/liquids/papers/114.pdf#page=38)
we work with regular and irregular Riccati functions. Fix a degree $n$
and let $m=\sqrt{\epsilon_r}$ in one nonmagnetic shell. For
$z=mkr$ and $u=z j_n(z)$ or $z y_n(z)$, the two tangential traces
are proportional to the column

$$
b_m(r)=\begin{pmatrix} u \\ w u' \end{pmatrix},
\qquad w_{\rm TM}=1/m,\quad w_{\rm TE}=m .
$$

A prime differentiates with respect to $z$. [radial.py](radial.py)
builds $B_m$ from the two columns. Start with coefficients $(1,0)^T$ in
the core. Across each interface impose $B_o c_o=B_i c_i$, subscripts
denoting outside and inside. Differentiate at one moving radius $R$,

$$
B_o\dot c_o=B_i\dot c_i + \dot B_i c_i -\dot B_o c_o,\qquad
\dot b_m=mk \begin{pmatrix}u'\\w[n(n+1)/z^2-1]u\end{pmatrix}.
$$

At a fixed interface the two matrix derivatives vanish. The last pair
$(A,B)$ in air corresponds to an incident regular wave minus a Mie
coefficient times an outgoing wave. The coefficient is
$-jB/(A-jB)$, giving $a_n$ for TM and $b_n$ for TE. This direct
two-by-two propagation is adequate here. High angular orders, many thin
layers or strong loss can require a
[scaled recurrence](https://doi.org/10.1364/AO.42.001710).

For an $x$-polarized plane wave traveling along $+z$, define
$F=\lim_{r\to\infty} r e^{jkr} E_{s,x}(-r\hat z)/E_{\rm inc}(0)$.
Using the [plane-wave efficiencies and amplitudes](https://web.gps.caltech.edu/~vijay/Papers/Aerosol/MieAlgorithmPaper.pdf#page=1)
with $x=ka_3$ gives

$$
Q_{\rm ext}=\frac{2}{x^2}\sum_n (2n+1)\Re(a_n+b_n),\qquad
Q_{\rm sca}=\frac{2}{x^2}\sum_n (2n+1)(|a_n|^2+|b_n|^2),
$$
$$
Q_{\rm abs}=Q_{\rm ext}-Q_{\rm sca},\qquad
F=\frac{j}{2k}\sum_n(-1)^n(2n+1)(a_n-b_n).
$$

We used 16 orders. Increasing to 22 changes the 900 MHz lossless slope
by less than $10^{-13}$. The [tests](test_layers.py) also remove both
internal interfaces by setting all layers equal, check the homogeneous
coefficients against a separate formula, check the small-sphere phase
and displace the interface in fresh radial solves.

## Sphere cut by a Cartesian cell

[geometry.py](geometry.py) computes each cell's volume fraction $p(R)$
inside a sphere and $\partial_R p$ analytically. Reflect cells into the
positive octant and use cell widths as length units. By the divergence
theorem the volume of intersection is

$$
3V=R A_{\rm curved}+\sum_{\rm faces}\pm x_f A_f,
\qquad \frac{dV}{dR}=A_{\rm curved}.
$$

Here $x_f$ is the coordinate normal to a box face, positive contribution
at the upper limit. $A_f$ is the part of that rectangle inside the
sphere, found by subtracting circular segments. The curved part can be
obtained by four corner differences at each limit along $x$. For
$y\ge a,z\ge b$, the arc subtends

$$
\phi(x)=\frac{\pi}{2}-\arcsin\frac{a}{\sqrt{R^2-x^2}}
-\arcsin\frac{b}{\sqrt{R^2-x^2}}.
$$

Integrate $R\phi(x)\,dx$ up to $\sqrt{R^2-a^2-b^2}$. A primitive for
the first arcsine with $v=\sqrt{R^2-a^2-x^2}$ is

$$
x\arcsin(a/\sqrt{R^2-x^2})+
a\operatorname{atan2}(x,v)-R\operatorname{atan2}(ax,Rv).
$$

Restore physical units by dividing the unit-cell area by the cell
width to get the fraction derivative per metre. The volume and area
sums recover $4\pi R^3/3$ and $4\pi R^2$ to within $10^{-12}$ relative
on the test grids. A separate displacement checks individual cells.

## One solve for the value and shape derivative

[cartesian.py](cartesian.py) assigns layer fractions by differencing
the three cumulative fills, adding air on the outside. In the tensor
rule we approximate each cut interface as locally flat with the normal
pointing from the sphere center to the cell center. The
[tangential arithmetic and normal harmonic averages](https://meep.readthedocs.io/en/stable/Subpixel_Smoothing/)
model continuity of tangential electric field and normal displacement.
For layer fractions $p_i$,

$$
\epsilon_t=\sum_i p_i\epsilon_i,\quad
\epsilon_n=(\sum_i p_i/\epsilon_i)^{-1},\quad
\chi=(\epsilon_t-1)I+(\epsilon_n-\epsilon_t)\hat r\hat r^T.
$$

Differentiating these two means is exact for this particular cell
model. The unit normal stays fixed as the 70 mm interface moves.
No cell reaches two interfaces. Scalar arithmetic averaging at just
this boundary retains the other tensor averages. Snapping just this
boundary to cell centers leaves no derivative between crossings.

For the voxel-average incident plane wave $e_0$ of 1 V/m amplitude
solve $e=e_0+G\chi e$. In the backward direction the reciprocal test
wave equals the original incident wave. By symmetry of $G$ and $\chi$,

$$
F=\frac{k^2 h^3}{4\pi}\sum_c e_{0c}^T\chi_c e_c,\quad
\partial_R F=\frac{k^2 h^3}{4\pi}\sum_c e_c^T(\partial_R\chi_c)e_c.
$$

These products use an ordinary transpose. Power uses the conjugate.
We compute extinction by incident work, heat by local material loss,
and scattering by integrating the far field. The complex GMRES
relative tolerance is $10^{-10}$. The [Cartesian integrals](../volume/vie.py)
use order eight and [radiation](../volume/wave.py) uses 12 Gauss nodes
in $\cos\theta$ and 24 azimuths.

## Identifying the angular error

Project the outgoing complex amplitude on vector spherical harmonics.
Write $\mu=\cos\theta$, $\pi_n=P_n'(\mu)$,
$\tau_n=n\mu\pi_n-(n+1)\pi_{n-1}$. With far-field components $F_\theta$
and $F_\phi$ on the entire sphere set $U=-\sin\phi F_\phi$ and
$V=\cos\phi F_\theta$. Orthogonality gives the plane-wave components

$$
\begin{pmatrix}a_n\\b_n\end{pmatrix}
=\frac{jk}{2\pi n(n+1)}\int
\begin{pmatrix}\pi_n U+\tau_n V\\\tau_n U+\pi_n V\end{pmatrix} d\Omega.
$$

[modes.py](modes.py) reconstructs the axial response with the first
seven orders. The cubic grid can scatter into other azimuthal modes.
A projected $b_2$ for one incident wave can therefore differ from a
single-channel reflection coefficient, even slightly exceeding one in
magnitude. Its imaginary zero crossing monitors the phase error. We
make no identification of that crossing with a complex-frequency pole.
