# Diffusion and a close pair

## One circular conductor

Take peak phasors with $e^{j\omega\tau}$, real conductivity $\sigma>0$,
nominal permeability $\mu_0=4\pi\,10^{-7}$ H/m and slow axial variation.
Neglect displacement current in the metal. Write
$u^2=t=\omega\mu_0\sigma a^2$, $z=\sqrt{jt}=(1+j)a/\delta$ and
$R_0=1/(\pi a^2\sigma)$. The regular axial electric field is proportional
to $I_0(zr/a)$. Its surface value divided by total current is

$$
Z'=R_0 F(t),\qquad
F=\frac{z I_0(z)}{2I_1(z)}
=1+\frac{jt}{8}+O(t^2).
$$

[The continued fraction](https://dlmf.nist.gov/10.33.E1) gives
$2F=2+z^2/(4+z^2/(6+\cdots))$. Stop at 128. This expression in $t$
retains the exact DC derivative $\partial_f X'=\mu_0/4$.
For large $u$ use $2F=z\sum_{n=0}^{16}c_n z^{-n}$. Substitution of
$Q=I_0/I_1$ into $Q'=1-Q^2+Q/z$ gives $c_0=1$ and
$2c_n=n c_{n-1}-\sum_{k=1}^{n-1}c_k c_{n-k}$, consistent with
[the large-argument expansion](https://dlmf.nist.gov/10.40.E1).
The $c_1$ term supplies $R_0/4$. Set
$p=\operatorname{clip}((t-32^2)/(48^2-32^2),0,1)$ and weight the
large-argument result by $p^3(10-15p+6p^2)$. Both end slopes and
curvatures of the weight vanish. Clamp unused arguments too, so tensor
derivatives never see a reciprocal at zero.

For a like-for-like comparison with [the historical profile](../../../antsolve/kernels/profile.py),
use $\lambda=299.8\times10^6/f$ in metres with $f$ in Hz. Replace
$t$ by $2368.705\,\sigma a^2/\lambda$ and $R_0$ by
$2\sqrt{60/2368.705}/(\sigma a^2)$, retaining even the historical
rounding. At the upper switch the matched result is
$0.21481570+j0.21343036$ Ω/m. Using $2\pi f\mu_0$ directly gives
$0.21474454+j0.21335920$ Ω/m. The latter difference is separate
from the branch error. [The independent slope calculation](reference.py)
uses $I'_0=I_1$ and $I'_1=(I_0+I_2)/2$ at 60 decimal digits.

For a tube with bore fraction $b$, impose zero azimuthal magnetic field
at $r/a=b$. The solution combines $I_0$ and $K_0$ as in
[Lovrić, Boras and Vujević, §2](https://www.jpier.org/ac_api/download.php?id=10121503#page=3).
[The implementation](section.py) divides out the growing exponential.
Another check integrates the radial equation on $b\le\rho=r/a\le1$
for $k=\rho E'/(jt E)$. With $k(b)=0$,
$k'=\rho-jt k^2/\rho$ and $Z'/R_0=1/(2k(1))$. Complex relative
disagreement stays below $5\times10^{-14}$ at $u=0.01,1,8,110$ and
$b=0.5,0.9,0.99$. At $u=0.01$ resistance agrees with
$R_0/(1-b^2)$ within $10^{-11}$ relative. At $u=10^4$ all three
walls recover the solid impedance to $10^{-12}$. Very small reactance
of a thin tube near DC can lose relative precision in the Bessel formula.

## Two solid parallel conductors

This magnetoquasistatic calculation assumes a uniform cross section and
equal radii. See [Patel et al.](https://arxiv.org/pdf/1303.5452#page=4)
for the general surface admittance approach. Here symmetry permits direct
matching of regular interior fields to incident and scattered exterior
cylindrical harmonics. Each angular origin faces the other wire. Normalize
the axial field by $j\omega\mu_0 I/(2\pi)$ using the current of the local
wire. Outside, the mean self field contains $\log\rho$, so its derivative
is one at $\rho=1$. The mean surface field is $v=I_0(z)/(zI_1(z))$.

For $n\ge1$, write the exterior harmonic as
$(A_n\rho^{-n}+B_n\rho^n)\cos(n\theta)$ and the interior harmonic as
$U_n I_n(z\rho)\cos(n\theta)/I_n(z)$. Matching the field and its normal
derivative gives

$$
\gamma_n=n+z I_{n+1}(z)/I_n(z),\qquad
U_n=\frac{2n B_n}{\gamma_n+n},\qquad
A_n=-r_n B_n,\qquad r_n=\frac{I_{n+1}(z)}{I_{n-1}(z)}.
$$

Set $s_n=(2x)^{-n}$. Let $\epsilon=\pm1$ denote the signed current
ratio between the two conductors. Expanding the neighbor's logarithm and inverse powers
about the local axis gives

$$
T_{nm}=\binom{n+m-1}{n}s_n s_m,\qquad
B_n=\epsilon\left(\sum_m T_{nm} A_m-\frac{s_n}{n}\right).
$$

Solve the resulting linear system for $A$ and differentiate the system
at fixed $u$, using $\partial_x T_{nm}=-(n+m)T_{nm}/x$.
The normalized axial voltage gradient is
$V=v-\epsilon(\log(2x)+s^T A)$ up to a real constant from the remote
return. That constant affects common-mode reactance. Only
$L=\Im V/\Im v$ enters the reported heating.

Independently integrate inward Poynting flux and volume Joule heating.
With $U_0=v$, both equal the voltage result after normalization,

$$
L=1+\frac{\sum_{n\ge1}\Im\gamma_n |U_n|^2}{-2\Im v}
=\frac{u^2}{-\Im v}\int_0^1\rho\sum_{n\ge0}w_n
\left|U_n\frac{I_n(z\rho)}{I_n(z)}\right|^2 d\rho,
\qquad w_0=1,\quad w_{n>0}=1/2.
$$

At $u=1,8,10,110$ and $x=1.01,1.1,2$ on both drives, 64-point radial
Gauss quadrature and the flux check agree with the voltage result to
$6.5\times10^{-14}$ relative. Centered differences perturb $x$ by
$10^{-4}$ and $5\times10^{-5}$ times the gap $x-1$. Their largest
relative discrepancy with the differentiated solve was $9.36\times10^{-9}$.

[Dwight, §VIII](https://www.worldradiohistory.com/Archive-AIEE/Journal-Of-The-AIEE-1923-09.pdf#page=78)
gives a separate finite-depth example. His $s/a=4$ and $b=10$ correspond
to $x=2$ and $u=10$. The return circuit gives 1.12908 against his
1.129. Equal parallel currents give 1.10152 against 1.101. The latter
differs by slightly more than half a unit in the last printed place.
At $u=10^6$ differential $L$ and its slope approach
$x/\sqrt{x^2-1}$ and $-(x^2-1)^{-3/2}$ within $2\times10^{-4}$
relative. The in-phase excesses at 1.1 and 2 round to 0.299 and 0.116,
matching [Smith, Table I](https://cloud3.bcra.org.uk/cdn/gibson/_misc_papers/Proximity_Effect/Smith_Proximity_Effect__1.1661474.pdf#page=6).
These are calculated controls. Smith's measured profiles concern four
and five conductors.

## An approximation for differential pairs

Set $\epsilon=-1$ and replace every $r_n$ by $r^n$ with $r=r_1$.
This is the reflection of a perfect cylinder with complex effective
radius $a\sqrt{r}$. Write $d=\sqrt{x^2-r}$ and $p=1/(x+d)$
on the principal branch. Substitution in the translation equation gives
$A_n=-(rp)^n/n$ and $V=v+\log(x+d)$.

A first-order correction needs no matrix solve. Let $N$ be diagonal
with entries $n$, $R=\operatorname{diag}(r_n)$ and
$H=N(R^{-1}-T)$. Since $nT_{nm}=mT_{mn}$, $H$ is complex symmetric.
Then $HA=-s$ and the change in $s^T A$ is $A^T(dH)A$ to first order.
The transpose here is unconjugated. Substituting the approximate $A$
gives $C_n=p^{2n}(r_n-r^n)$ and

$$
V\simeq v+\log(x+d)-\sum_{n=1}^M C_n/n,\qquad
\partial_x V\simeq(1+2\sum_{n=1}^M C_n)/d.
$$

The [study](study.py) uses 41 log-spaced $u$ from 0.1 to 1000 plus
2, 3, 4, 8, 32 and 110. The ten spacings are 1.01, 1.015, 1.02, 1.05,
1.1, 1.25, 1.5, 2, 3 and 5. Relative errors compare to a 96-harmonic
solve on this grid. These sampled maxima give no bound outside it.

| Calculation | Maximum error in $L$ | Maximum error in $L_x$ |
|---|---:|---:|
| 8 harmonics | 19.2% | 60.7% |
| 72 harmonics | 3.47e−9 | 7.98e−8 |
| Effective radius alone | 0.781% | 8.55% |
| Correction through 8 | 0.0238% | 0.505% |
| Correction through 24 | 0.0237% | 0.505% |

The largest 8-harmonic errors occur at $x=1.01$, $u=1000$.
The worst corrected errors occur at $x=1.01$, near $u=3.16$ for
heating and $u=2$ for slope. More terms barely help there because
the expansion is first order in the reflection mismatch. The model
assumes opposite equal currents throughout. At much smaller $u$ or
higher angular order the scaled Bessel functions can still underflow.

## Loop power

[The loop calculation](loop.py) multiplies the distributed resistance
by $\int |I|^2 ds/2$ with eight Gauss points per internal interval.
For radiation, sum $I\hat{t}\exp(jk\hat{r}\cdot\mathbf r')ds$
on the same nodes. Project perpendicular to each ray, multiply by
$-j\eta k/(4\pi)$ and integrate squared magnitude over $2\eta$
on eight Gauss directions in cosine of polar angle and 16 equally
spaced azimuths. The last case repeats with orders 12 and 24, changing
heat and radiation by less than $10^{-9}$ relative. Compare their sum
to $\Re(VI_{\mathrm{port}}^*)/2$. The independent integrals use
the same solved current and free-space constants as Antsolve.
