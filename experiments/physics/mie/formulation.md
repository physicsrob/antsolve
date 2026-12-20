# Scattered reaction and its derivatives

Consider one homogeneous sphere of radius $a$ and relative permittivity $e$. Set $m=\sqrt e$ with positive real part and nonpositive imaginary part. The surrounding medium has real wavenumber $k$ and impedance $\eta$. Both media have the same permeability. Peak phasors vary as $\exp(+j\omega t)$, so $h_n=h_n^{(2)}$ is outgoing and $\operatorname{Im} e\le 0$ is passive. All sources and tests are exterior.

## From spherical waves to a reciprocal matrix

Use real spherical harmonics $Y_{np}$ scaled so that $\sum_p Y_{np}^2=1$ at any direction, with $2n+1$ members per degree. Their squared integral is $4\pi/(2n+1)$ by the [addition theorem](https://dlmf.nist.gov/14.30.E9). For $n\ge 1$, write $L=n(n+1)$, $u=kr$ and $Y=Y_{np}$. The outgoing electric waves are

$$
 \mathbf M = h_n(u)\frac{\nabla_\Omega Y\times\hat r}{\sqrt L},
 \qquad
 \mathbf N = \frac{\sqrt L h_n(u)}{u}Y\hat r
   +\frac{[u h_n(u)]'}{u}\frac{\nabla_\Omega Y}{\sqrt L}.
$$

A prime means differentiation in the function argument. Regular waves replace $h_n$ by $j_n$. Let $F_N$ and $F_M$ hold the outgoing waves dotted with each real point-current direction, with one row per point and one column per harmonic at degree $n$. [sphere.py](sphere.py) differentiates Cartesian harmonic recurrences along tangent vectors to handle both poles.

For unit incident regular waves let $R_N,R_M$ multiply the outgoing waves. The sphere is diagonal in these modes, as in [Reid, Section 7](https://homerreid.github.io/scuff-em-documentation/tex/scuffSpherical.pdf#page=18). In our convention the free-space electric dyadic expansion contributes $-jk$ to the regular–outgoing product. The factor from electric current to electric field is $-j\eta k$. Applying the reflection coefficients and taking **minus** the tested field gives

$$
 \Delta W = \frac{\eta k^2}{4\pi}\sum_{n=1}^\infty (2n+1)
 \left[R_N F_N F_N^T + R_M F_M F_M^T\right].
$$

This is a transpose without conjugation. The direct free-space singularity never enters. For a coincident moment at distance $d$, put $y=kd$, $h=h_n(y)$ and $t=[yh_n(y)]'/y$. Addition over $p$ gives radial and tangential entries

$$
 \begin{pmatrix}\Delta Z_r\\ \Delta Z_t\end{pmatrix}=
 \frac{\eta k^2}{4\pi}\sum_{n=1}^\infty (2n+1)
 \begin{pmatrix}R_N L(h/y)^2\\
 (R_N t^2+R_M h^2)/2\end{pmatrix}.
$$

These entries are in Ω/m². For a length-integrated wire basis they become ohms.

## Interface solution and scaling

At $x=ka$, use $J=j_n(x)$, $V=[xj_n(x)]'$, $H=h_n(x)$ and $Q=[xh_n(x)]'$. Let $U=j_n(mx)$ and $W=[zj_n(z)]'_{z=mx}$. Match tangential electric and magnetic fields. For polarization $P$, the physical reflected and transmitted coefficients solve

$$
 \begin{pmatrix}
 H & -s_P U\\
 Q & -W/s_P
 \end{pmatrix}
 \begin{pmatrix}R_P\\ T_P\end{pmatrix}
 =-\begin{pmatrix}J\\ V\end{pmatrix},
 \qquad s_N=m,\quad s_M=1.
$$

[fields.py](fields.py) solves these two systems directly using SciPy's unscaled functions at moderate degree. High orders near the surface need a different evaluation. Following [Majic and Le Ru, 2020](https://www.wgtn.ac.nz/__data/assets/pdf_file/0004/1871653/2020-AO-Numerically-stable-formulation-of-Mie-theory-for-a-dipole-close-to-the-surface.pdf#page=2), extract the large and small factors analytically. With $c_n=(2n-1)!!$, define

$$
 \bar j_n(z)=\frac{(2n+1)c_n}{z^n}j_n(z),
 \quad \bar h_n(z)=\frac{z^{n+1}}{j c_n}h_n(z),
 \quad f_n(z)=\frac{z^{2n+1}}{(2n+1)c_n^2}.
$$

For $V,Q,W$, apply the corresponding function's scaling **after** differentiation. The regular factor uses backward recurrence in $n$ seeded by its power series. The outgoing factor uses a real forward recurrence for the irregular contribution, adding $-j f_n(z)\bar j_n(z)$ explicitly at real arguments. This retains the small radiating component. Evaluating the interface determinants gives

$$
 R_P=-j f_n(x)\bar R_P,\qquad
 \bar R_P=\frac{s_P^2\bar U\bar V-\bar W\bar J}
                 {\bar W\bar H-s_P^2\bar U\bar Q}.
$$

Define scaled features $\bar F_P=-j\sqrt{(2n+1) f_n(x)} F_P$. Form them directly using $(a/r)^{n+1}/\sqrt{x}$ times each wave with its radial functions scaled. The matrix sum now has prefactor $j\eta k^2/(4\pi)$ and terms $\bar R_P\bar F_P\bar F_P^T$. Neither the enormous outgoing functions nor their tiny reflection coefficients must be represented separately. For the point study the geometric decay is $(a/d)^{2n+2}$. The distance derivative introduces another factor growing with $n$, which explains the slower [slope convergence](evidence.md#closing-the-air-gap).

## Differentiation and the tube solve

Material dependence is confined to $\bar R_P$. Differentiate its quotient using $\partial_e\bar U=-x^2\bar j_{n+1}(mx)/[2(2n+3)]$. For distance differentiate each radial factor before rescaling. Writing $q=[y h_n(y)]'$, the spherical wave equation gives

$$
 h'=(q-h)/y,\quad (h/y)'=(q-2h)/y^2,\quad
 t'=\big((L-y^2)h-q\big)/y^2 .
$$

Multiply by $k$ and differentiate **both** copies of each wave in a self term.

[wire.py](wire.py) extends the [bare tube integral](../../galerkin/reference.md#spectral-kernel) to currents of both parities. At normalized axial position $\xi$, the functions are $\cos(n\arcsin\xi)$ for odd $n$ and $\sin(n\arcsin\xi)$ for even $n$. Their positive-phase transforms are $\pi n J_n(q)/q$ and $j\pi n J_n(q)/q$. Opposite parities decouple in vacuum. Within each parity the phase cancels and the [diagonal tail subtraction](https://dlmf.nist.gov/10.22.E55) holds. For sphere coupling, project each $\bar F_P$ using midpoint quadrature in $\arccos\xi$ and uniform averages around the actual rings. Take outer products only after projection.

Let $A$ be the bare wire matrix, $b$ the drive projection and $c$ the loaded solution. For parameter $p$ affecting the sphere alone, reciprocity gives

$$
 (A+\Delta W)c=b,\qquad Z=(b^T c)^{-1},\qquad
 \partial_p Z=(Zc)^T(\partial_p\Delta W)(Zc).
$$

The frozen-current control replaces $\Delta Z$ by $(Z_0c_0)^T\Delta W(Z_0c_0)$ using the bare current. It retains the sphere's full material response. The linear control also replaces $\Delta W$ by $(e-1)\partial_e\Delta W|_1$.

## Field checks

The direct interface calculation shares the incident modal projection with the scaled solution. It obtains its own transmitted fields and far radiation using $T_P$ and $R_P$. Add the bare far field of the **loaded** current coherently to the sphere radiation. Compare integrated radiated power plus $-k\,\operatorname{Im}(e)\int |E|^2 dV/(2\eta)$ against feed power. Also compare volume loss with inward time-average Poynting flux at the interface.

Apply [Pávó et al., Eq. 10](https://real.mtak.hu/85341/1/Efficient_Perturbation_Method_for_Computing_Two_Port_Parameter_Changes_u.pdf#page=2) to two nearby loaded configurations normalized to the same unit current. The material slope is $-jk\int E\cdot E\,dV/\eta$. For a small translation along unit vector $\hat v$, the changed volume is a thin shell with signed thickness proportional to $\hat v\cdot\hat r$. The two fields in that shell approach the inner and outer traces. They share tangential $E$ and normal displacement, as in the [moving-interface rule of Johnson et al.](https://math.mit.edu/~stevenj/papers/JohnsonIb02.pdf#page=3). Using the **interior** electric field yields

$$
 \partial_v Z =
 -\frac{jk}{\eta}(e-1)\int_{\partial V}
 (\hat v\cdot\hat r)\left(E_\theta^2+E_\phi^2+e E_r^2\right)\,dA .
$$

The products here are unconjugated, including for lossy media. Moving a point source outward is equivalent to translating the sphere in the opposite direction. A separate [Cartesian check at unity contrast](checks.py) integrates the bare fields directly over the sphere for four noncollinear moments. It bypasses all modal projections.
