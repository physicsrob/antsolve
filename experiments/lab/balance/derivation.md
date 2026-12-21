# One trial current, two distance calculations

Use positive time dependence, a hollow perfectly conducting tube in air
and a uniform 2 mm voltage span centred at the origin. Keep one surface
current independent of azimuth, with total axial amplitude
$F(z)=\cos(\pi z/L)$ for $|z|\le L/2$ and zero beyond. Its average over
the driven span $g$ is $N=\sin(\pi g/2L)/(\pi g/2L)$. The feed reaction
therefore needs a division by $N^2$. Use $\eta=376.73$ Ω and
$c=299.8$ Mm/s as in the historical calculation.

In units of $L$, let $u$ be the absolute axial separation and
$K=kL=2\pi L/\lambda$. The current and charge overlap functions are

$$
C(u)=\tfrac12[(1-u)\cos(\pi u)+\sin(\pi u)/\pi],\quad
D(u)=\tfrac{\pi^2}{2}[(1-u)\cos(\pi u)-\sin(\pi u)/\pi].
$$

They follow by integrating the product of two shifted cosines and the
product of their derivatives with respect to $z/L$. Charge continuity
gives the minus sign on $D/K$ below. The electric field integral equation
tested with the same current gives

$$
 Z=\frac{j\eta}{2\pi N^2}
 \left[\int_0^1\left(K C(u)-D(u)/K\right)
 \left\langle\frac{e^{-jK r}}{r}\right\rangle_\phi du
 +\frac{T D(0)}{K}\right],\qquad
 r^2=u^2+4(a/L)^2\sin^2(\phi/2).
$$

The angle brackets average the distance kernel around the tube. The
integral includes both source orderings. The added term represents the
[radial polarization approximation](../../../research/physics/insulated-wires.md#what-the-literature-gives-us).
For a partially covered trial, multiply $T$ by the fraction of the
integral of $|F'|^2$ under the jacket. For an air film change the lower
limit of the dielectric logarithm alone.

## Give the logarithm its own term

Write $A=K-\pi^2/K$, $B=K/\pi+\pi/K$. Twice the overlap factor is
$A(1-u)\cos(\pi u)+B\sin(\pi u)$. Its value at zero is $A$.
Extract that static part. For a fixed transverse offset $d$ the integral
of $1/\sqrt{u^2+d^2}$ over the unit interval is
$\operatorname{asinh}(1/d)$. Averaging the leading $\log(2/d)$ gives
$\log(2L/a)$ because the mean of $\log(2|\sin(\phi/2)|)$ vanishes.
Take $r=u$ only in the integrable remainder.

Set $t_\pm=\pi\pm K$ and
$J(t)=\int_0^t(\cos s-1)\,ds/s$. Let
$U(t)=J(t)-\sin(t)/t$ and
$V(t)=\operatorname{Si}(t)-(1-\cos(t))/t$, using their continuous limits.
Product-to-sum identities give the following resistance and reactance,
each in units of $\eta/(4\pi N^2)$.

$$
R_*=\tfrac A2[V(t_+)-V(t_-)]+\tfrac B2[J(t_-)-J(t_+)]
$$

$$
X_*=A\log(2L/a)+\tfrac A2[U(t_-)+U(t_+)]
+\tfrac B2[\operatorname{Si}(t_-)+\operatorname{Si}(t_+)]+\pi^2 T/K .
$$

[The series](https://dlmf.nist.gov/6.6) for $J$ and $\operatorname{Si}$
are the real and imaginary parts of $\sum_{n\ge1}(jt)^n/(n\,n!)$.
The script keeps 48 terms and bisects the first zero. It checks $R$
against radiation from the thin current. For direction cosine $v$, the
transform of the trial on the unit interval centred at zero is
$2\pi\cos(Kv/2)/(\pi^2-(Kv)^2)$. Integrate its squared modulus times
$1-v^2$ on $[-1,1]$ and multiply by $\eta K^2/(8\pi N^2)$.

## Keep the actual cylindrical distance

The second calculation keeps the same current and coating approximation.
For $q=u^2+4(a/L)^2$, the static angle average is
$2\operatorname{K}(1-u^2/q)/(\pi\sqrt q)$, with the complete elliptic
integral written in parameter notation. Use the complementary parameter
near contact. Average $(\exp(-jKr)-1)/r$ directly. The map $u=t^4$
resolves the remaining integrable logarithm. Increasing both Gauss
orders from 64 to 128 moved the impedances by less than
$5\times10^{-10}$ Ω in the sampled cases. This checks integration for
a fixed current. Relaxing the assumed current and solving the actual
material boundary problem has a much larger effect.
