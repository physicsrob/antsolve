# Galerkin interaction of two straight wires

The source integral can be evaluated analytically for every receiving coordinate. The two traveling-wave moments reduce to sine and cosine integrals at the source endpoints. The constant moment has a convergent real-moment recurrence. For electrically short, nearby segments this leaves **one smooth, panelled integral along the receiving wire**. All nine entries and their geometry derivatives share the same line moments and quadrature nodes.

The calculation below uses the dimensionless lengths and the ordered pair in the [problem](../galerkin-wire-integrals.md). The kernel is $e^{-iR}/R$, the radius belongs to the receiver, and the answer is the block before the impedance prefactor. The [implementation](interaction.py) returns a complex $3\times3$ matrix and twelve complex $3\times3$ derivative matrices.

## Endpoint terms

Write $f=(1,\sin,\cos-1)^T$, $c=u\cdot v$, and $[F]_t=F(T)-F(-T)$, with the analogous convention for $s$. At fixed $s$ define three column vectors

$$
J=\int Gf(t)\,dt,\qquad E=[G f(t)]_t,\qquad
Q=E-\int Gf'(t)\,dt=E-(0,J_0+J_2,-J_1)^T.
$$

The source integral of $f(t)\partial_t G$ is $Q$. Applying integration by parts in $s$ gives

$$
\boxed{M=\int_{-S}^{S}\big(c f(s)J^T+f'(s)Q^T\big)\,ds-[f(s)Q^T]_s.}
$$

In particular the area term from the mixed derivative is $-\iint f'(s)f'(t)^T G$. The two positive edge terms are $\int f'(s)[f(t)^TG]_t\,ds$ and $[f(s)\int f'(t)^TG\,dt]_s$. The corner term is $-[f(s)[f(t)^TG]_t]_s$. This gives a quick sign check on the constant entry, $M_{00}=c\iint G-[\,[G]_t\,]_s$. All transposes here are ordinary transposes.

## Source primitives

Let $z=\delta+su$, $p=z\cdot v$, $b=\sqrt{a^2+|z\times v|^2}$, $x=t-p$, $x_\pm=\pm T-p$. Then $R=\operatorname{hypot}(x,b)$. Put $h=\operatorname{asinh}(x/b)$ so $x=b\sinh h$, $R=b\cosh h$ and $dt/R=dh$. All roots are positive. The substitution places extra resolution near the orthogonal projection when used for numerical integration. [Johnston and Elliott, *A sinh transformation for evaluating nearly singular boundary element integrals*](https://doi.org/10.1002/nme.1208)

For $q=\pm1$, set $y_q=R-qx=b e^{-qh}$ and $F(y)=\mathrm{Ci}(y)-i\mathrm{Si}(y)$. Since $F'(y)=e^{-iy}/y$ and $dh=-q\,dy_q/y_q$,

$$
U_q=\int_{-T}^T e^{iqt}G\,dt
=-q e^{iqp}[F(y_q)]_t.
$$

Both arguments are positive reals, so the ordinary real $\mathrm{Ci},\mathrm{Si}$ suffice. Use $b^2/(R+|x|)$ for the small root when $qx>0$. Recover $J_1=(U_+-U_-)/(2i)$ and $J_2=(U_++U_-)/2-J_0$. The two traveling waves must be evaluated separately since $G$ is complex. [NIST DLMF §6.2, function and branch definitions](https://dlmf.nist.gov/6.2)

For the constant let $A_n=\int R^n\,dh$. Differentiating $xR^{n-1}$ with respect to $x$ gives

$$
A_0=[h]_t,\quad A_1=2T,\quad
A_n=\frac{[xR^{n-1}]_t+(n-1)b^2 A_{n-2}}{n}\quad(n\ge2).
$$

The same sequence gives the two scalar quantities needed for values and slopes,

$$
J_0=\sum_{n\ge0}\frac{(-i)^n}{n!}A_n,\qquad
I=\int e^{-iR}dt=\sum_{n\ge0}\frac{(-i)^n}{n!}A_{n+1}.
$$

Take $R_*=\max(R_-,R_+)$. After degree $N$ the absolute truncation bounds are $A_0 R_*^{N+1}/(N+1)!$ and $2T R_*^{N+1}/(N+1)!$, respectively. These follow from the real-argument integral remainder for $e^{-iR}$, whose derivatives have modulus one. For binary64 the code uses the recurrence through a next-term factor below $2\times10^{-18}$, at $R_*\le4$.

The endpoint differences can lose digits on distant or very short intervals, particularly in $J_2$. The implementation uses the analytical path when $R_*\le4$, $|p|+b\le8T$, and $T\ge10^{-4}$. Else it integrates the three line moments and their first partial derivatives on physical $t$ panels, evaluating $\cos t-1=-2\sin^2(t/2)$. The thresholds select numerical formulas for the same function. This fallback also avoids large alternating Taylor terms on electrically long segments. It is the only inner quadrature in the evaluator.

## Geometry derivatives

Write $\ell=\log b$. For any member $g$ of the real basis let $J_g=\int Gg(t)\,dt$. Holding the other two line parameters fixed gives

$$
\partial_p J_g=J_{g'}-[Gg]_t,\qquad
\partial_T J_g=G(T)g(T)+G(-T)g(-T).
$$

The first identity follows by integration by parts since $\partial_p G=-\partial_t G$. For a traveling wave, differentiation of $\log y_q$ at fixed $x$ gives $1+qx/R$. For the constant primitive instead use $\partial_\ell h=-x/R$ at each endpoint and $\partial_\ell R|_h=R$. Combining the results, with $g=C_g+A\sin t+B\cos t$, gives

$$
\partial_\ell J_g=
\left[e^{-iR}\left(-\frac{x}{R}g+i g'\right)\right]_t-i C_g I .
$$

In basis order $C_g=(1,0,-1)$. On the physical-coordinate fallback the same derivatives follow from $H_1=-(1+iR)G/R^2$, by integrating $-xH_1 g$ and $b^2H_1 g$ for the $p,\ell$ partials. $T$ still uses the endpoint formula.

For a differential of any input hold $s/S$ fixed. With $w=z\times v$,

$$
ds=(s/S)dS,\quad dz=d\delta+u\,ds+s\,du,\quad dp=v\cdot dz+z\cdot dv,
\qquad d\ell=\frac{a\,da+w\cdot(dz\times v+z\times dv)}{b^2}.
$$

Use $dJ=J_p\,dp+J_\ell\,d\ell+J_T\,dT$. Differentiate $E$ directly at the two ends. At $t=\beta T$, $\beta=\pm1$, let $D=z-tv$. Then $dG=H_1(D\cdot(dz-t\,dv-\beta v\,dT)+a\,da)$, and $dg(t)=\beta g'(t)dT$. The four corner differences $\delta+s u-t v$ use compensated products and summation. At a shared tip a displacement rounding error is multiplied by a factor of order $1/a^3$ in the derivative of $G$.

Differentiate the boxed expression, including $dc=v\cdot du+u\cdot dv$, both endpoint basis values, and the receiving integration weight, whose logarithmic derivative is $dS/S$. A world-axis rotation through a segment center has $du=e_j\times u$ or $dv=e_j\times v$. There is no division by $|u\times v|$ in the moments or their derivatives. At fixed centers a tilt can change $p$ and $b$ even when $dc=0$ at exact parallelism.

The derivative routine keeps the accepted normalized panel edges fixed. Any such partition has the same exact integral. Panel motion cancels at interior edges in the continuum, and the Jacobian is itself refined. This computes derivatives of the physical integral through mesh and formula switches. Switching finite quadrature rules can introduce changes on the scale of their numerical errors.

### Alternative reduction for an existing line-field solver

There is also a source-first expression with elementary endpoints for the pure sine and cosine components. It follows from the same primitives and explains the endpoint structure of the repository's [direct sinusoidal line response](../../antsolve/solvers/sinusoidal.py). Let $\ell_s=(z\times v)\cdot(u\times v)/b^2$. Use $p_s=c$ and differentiate $Q_g=[Gg]_t-J_{g'}$ in $s$ to obtain

$$
\int g(t)(cG-G_{st})\,dt =
 c J_{g+g''}
 -[g G_s+c g' G]_t
 +\ell_s [e^{-iR}(-xg'/R+i g'')]_t.
$$

Here $G_s=H_1 D\cdot u$. In the requested basis $g+g''$ is $1,0,-1$, respectively. Thus the sole non-elementary source quantity in this version is $J_0$. Integrating this field against $f_m(s)$ gives the same block. The benchmark below uses the boxed weak form, which uses the undifferentiated kernel on the edges and at the four corners for values.

## Quadrature and error control

The outer rule is composite Gauss–Legendre. Its initial mesh resolves three softened distances, to each source endpoint and to the source line. Each is of the form $r(s)=\sqrt{a^2+|o+s v_0|^2}$. On each interval minimize the quadratic by clipping the projection to the interval. Bisect until its width $L$ satisfies $L|v_0|\le2\min r$ for every feature and $L\le2$. A constant feature passes immediately. The inner fallback applies the same test to $\sqrt{b^2+(t-p)^2}$. The phase-width limit matters for long wires. This geometric predivision prevents two low-order rules from agreeing merely because both missed a narrow peak.

Use orders $8,12,18,26,38,56,80$, reusing the geometry-based partition. For each of the 117 complex outputs take the modulus of the change with order. Stop after two successive comparisons satisfy $|\Delta z|\le\mathrm{atol}+\mathrm{rtol}|z|$ for every output. The final change is an **empirical quadrature error estimate**. It excludes rounding, cancellation and common bias between orders. The routine raises an error on exhausting the order sequence. The series truncation bounds above apply independently. The reported near-zero errors below measure the actual double-precision floor on the tested geometries.

## Independent check

The reference directly contracts the Cartesian Hessian of the original kernel. Put $H_j=(R^{-1}d/dR)^jG$, $A=D\cdot u$, $B=D\cdot v$. Then the scalar kernel in the statement and its fixed-coordinate differential are

$$
\begin{aligned}
K &= c(G+H_1)+AB H_2,\\
dK &= dc(G+H_1)+(B\,dA+A\,dB)H_2
  +\{c(H_1+H_2)+AB H_3\}(D\cdot dD+a\,da).
\end{aligned}
$$

Here $H_2=e^{-iR}(3+3iR-R^2)/R^5$ and $H_3=e^{-iR}(-15-15iR+6R^2+iR^3)/R^7$. The sign of the Hessian term follows from $D_t=-v$ and the leading minus on $G_{st}$. The reference integrates $f_m(s)f_n(t)K$ and $f_m(s)f_n(t)dK$ directly. Its two length derivatives use Leibniz's rule on the original integral, i.e. the sum of the two corresponding edge integrals.

Reference arithmetic uses NumPy extended precision (64 significand bits on the test machine). Gauss roots and weights are Newton-refined in that precision. The source rule uses $t=p+b\sinh h$ with its full Jacobian. The receiver uses uniform panels of order 12, doubling panel count and raising source order up to 240. Convergence requires changes below $3\times10^{-12}(1+|z|)$ for every entry. A second direct calculation changes to a geometry-graded mesh with order 128 on both axes. The CSVs record both reference comparisons, which are useful where cancellation limits the direct calculation itself.

The geometries and signed displacements are specified in [verify.py](verify.py). The close skew pair has an interior closest approach of 0.001 with $a=0.002$. The shared tip has $s=S,t=-T$, $a=0.003$ and two oblique tangents. The parallel tilt holds $\delta=(0.011,0.016,0.021)$ fixed, with $u=\hat z$, $v=(\sin\theta,0,\cos\theta)$ and $a=0.004$. The coincident test uses equal half-lengths and equal centers. The long and remote cases exercise the quadrature fallback.

## Results in double precision

For the supplied geometry the results are

$$
\begin{aligned}
M_{00} &=-8.474497739794533-0.1006627350029291\,i,\\
M_{12} &=0.008771001754968345+1.850488513694742\times10^{-7}\,i,\\
\partial_\theta M_{00} &=12.51975271856036+0.07555413167952725\,i\quad\text{per radian}.
\end{aligned}
$$

All 99 complex matrix values and 1,188 complex first derivatives appear in [entries.csv](entries.csv), including reference values and individual errors. In the table, the two error columns give maximum absolute complex discrepancies at the adaptively converged order. The timing columns use a separate matched-accuracy test.

| Pair | Max value error | Max derivative error | Weak form, ms | Direct, ms |
|---|---:|---:|---:|---:|
| Supplied skew | 5.3e−16 | 1.5e−14 | 1.47 | 1.48 |
| Close skew | 1.3e−15 | 2.5e−14 | 2.23 | 72.16 |
| Shared endpoint | 1.6e−14 | 8.9e−12 | 2.81 | 5.13 |
| Tilt −1e−5 rad | 1.3e−15 | 1.0e−13 | 1.81 | 6.86 |
| Parallel | 4.0e−15 | 2.5e−13 | 1.75 | 7.00 |
| Tilt +1e−5 rad | 1.7e−15 | 8.3e−14 | 1.81 | 6.97 |
| Antiparallel | 4.0e−15 | 2.5e−13 | 1.75 | 7.12 |
| Tilt 1e−5 rad from antiparallel | 1.3e−15 | 1.0e−13 | 1.80 | 6.88 |
| Coincident | 4.9e−14 | 8.8e−12 | 1.99 | 14.89 |
| Electrically long | 2.5e−15 | 5.0e−15 | 2.27 | 2.36 |
| Remote | 7.0e−17 | 3.4e−16 | 1.26 | 0.43 |

The largest absolute derivative discrepancy, $8.94\times10^{-12}$, was in the shared-tip radius derivative of $M_{00}$, whose magnitude is $1.11\times10^5$. Over all tests the largest absolute discrepancies for displacement, half-length and rotation derivatives were $4.13\times10^{-13}$, $2.86\times10^{-13}$ and $7.03\times10^{-14}$ per radian, respectively. For $|z_{\rm ref}|\ge10^{-6}$ the worst ordinary relative errors were $2.23\times10^{-12}$ for values and $6.40\times10^{-11}$ for derivatives.

For the four matrix entries with $|M_{\rm ref}|<10^{-8}$, the largest absolute error was $7.10\times10^{-15}$. These were the odd-parity entries for coincident segments. Across all 169 near-zero values and derivatives the largest absolute error was $3.34\times10^{-13}$, for $\partial_a M_{10}$ on the coincident pair, which vanishes by parity. Among the 306 outputs with $|\operatorname{Im}z_{\rm ref}|<10^{-8}$, the maximum absolute imaginary-part discrepancy was $6.32\times10^{-15}$. The two extended-precision direct reference meshes agreed within $1.60\times10^{-14}$ in the scaled metric $|\Delta z|/(1+|z|)$ across the whole study.

### Tilt through parallelism

| Source tilt, rad | $\operatorname{Re} M_{00}$ | $\operatorname{Re}\,\partial_\theta M_{00}$ | $\operatorname{Im}\,\partial_\theta M_{00}$ |
|---:|---:|---:|---:|
| −1e−5 | −28.32406624537 | 21.37820647254 | −4.18769670e−6 |
| 0 | −28.32385243758 | 21.38335311622 | −2.92531807e−6 |
| +1e−5 | −28.32363857831 | 21.38849931508 | −1.66293945e−6 |

A centered secant of the two tilted values gives $21.38335304203-2.92530861\times10^{-6}i$ per radian. The largest secant discrepancy over the nine entries is $9.28\times10^{-8}$ at this finite step. The direct differentiated integral verifies the derivatives at each of the three angles separately.

### Matched-accuracy timings

Each timed call returns the matrix and the full Jacobian. Both methods must meet $|z-z_{\rm ref}|/(1+|z_{\rm ref}|)\le10^{-10}$ **for every component**. The timings are medians of five warm one-thread calls on an Intel Core Ultra 5 125H with NumPy 2.5.0 and SciPy 1.18.0. They include panel construction and assembly. Quadrature-node generation, order selection and the extended-precision reference are outside the timed call. The weak form uses the first passing order from a fixed grid. The direct baseline takes the fastest first-passing configuration among three grids, covering Cartesian tensor quadrature, uniform receiver panels with mapped source nodes, and geometrically graded receiver panels with mapped source nodes. Orders, actual achieved errors and reference refinements are in [summary.csv](summary.csv).

The close skew case took about 32 times as long with direct integration. Its narrow distance minimum enters the original derivative integrand through $H_3$, while the weak form integrates the source moments analytically. At the remote pair an $8\times8$ direct rule passed and took about one third of the weak-form time. The supplied case took essentially the same time with either method. These are measurements of the Python implementations at a common acceptance tolerance.

## Running the calculation

From this directory, with NumPy and SciPy available,

```python
from interaction import Pair, converged, PARAMETERS

pair = Pair([0.09, 0.08, -0.04], [0, 0, 1], [0.6, 0, 0.8], 0.25, 0.19, 0.01)
M, jac, error_estimate, order = converged(pair)
tilt_derivative = jac[PARAMETERS.index("vy")]
```

Here `vy` means rotation of the source about the world $y$ axis. `error_estimate[0]` is the matrix's last absolute order change and the other twelve slices follow Jacobian order. For physical displacement or length in meters at fixed frequency, first apply the given $k$ scaling to the inputs, then multiply its dimensionless derivative by $k$. Rotation derivatives already use radians.

To reproduce the CSVs from this directory in the repository environment,

```sh
OPENBLAS_NUM_THREADS=1 ../../.venv-scipy/bin/python verify.py entries.csv > summary.csv
```
