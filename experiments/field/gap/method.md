# Source work on a half meridian

Use metres, peak phasors $e^{j\omega t}$ and $Q=2\pi r H_\phi$ in amperes.
The [source implementation](../../../antsolve/solvers/axial/_feed.py)
uses the physical grid before identifying traces in connected air.
Set $f=2\pi jk/\eta$, let $g$ be the gap or voltage span, and keep
$z\ge0$ by symmetry. All reactions use an ordinary transpose.

## A voltage on continuous metal

On an open tube at $r=a$, distribute a unit peak voltage uniformly
along $|z|\le g/2$. For a test function $v$, write

$$
D(v)=g^{-1}\int_0^{g/2}\left(v(a^+,z)-v(a^-,z)\right)\,dz .
$$

The right hand side is $fD$ and the terminal current is $2D(Q)$.
The difference measures the surface current on the two faces. The factor
two restores the other half of the dipole.

## A current between end disks

On two closed rods, prescribe a uniform current $I$ flowing through
a circular area of radius $b\le a$ between the facing disks. The remaining
gap is air. The other metal surfaces are outside the current cylinder.
After integrating the radial derivative of the test, only its value on
the cylindrical boundary remains. The test vanishes at the axis.
For a one-ampere excitation the load is

$$
D(v)=\frac{2}{b^2}\int_0^{g/2}v(b,z)\,dz .
$$

At $b=a$ choose the inner copy of the rim. The two copies coincide
electrically throughout the air gap. The solver identifies those nodes
once. In either model the trace integral uses exact polynomial weights
on each element up to $g/2$, including contributions from both sides of
a shared node.

Ampère's law integrated over the current disk gives
$Q(b,z)-I=j k\pi b^2 \langle E_z\rangle_{\rm disk}/\eta$.
The integrated negative axial electric field is the voltage paired
with the prescribed current. Hence the solution at $I=1$ gives

$$
V=\frac{2}{f}\left(\frac{g}{b^2}-D(Q)\right)
 =\frac{2}{f}D(1-Q).
$$

Subtract pointwise to avoid the final subtraction of large sums.
Divide both $Q$ and $I$ by this complex voltage. This restores one volt
at the terminals and keeps the material derivative of the normalization.
It still requires a resolved value of $1-Q$ on the current boundary.

## Two independent local tests

Average the field along $z$ between the PEC disks. In the uniform current
region the average axial electric field has the form
$A J_0(kr)+j\eta I/(\pi k b^2)$. Its radial derivative determines the
average magnetic field by Faraday's law, since the radial electric field
vanishes at the end disks. Consequently

$$
\frac{\overline Q(r)}{\overline Q(b)}
 =\frac{r J_1(kr)}{b J_1(kb)},\quad 0<r\le b .
$$

The test compares this profile at all positive radial nodes inside the
source. No material exterior to the disks enters the ratio.

Independently, keep the drive at $b$ but integrate voltage over the full
disk of radius $a$. All impressed current crosses this area. Thus
$Z_{ab}=-g\eta(\overline Q(a)/I-1)/(j k\pi a^2)$.
For $\gamma_r=2J_1(kr)/(kr)$ and $P_b(r)=(s/b)^2\gamma_s$ with
$s=\min(r,b)$, a [confined combination of two test currents](../../assembly/feed/method.md#why-one-combination-cannot-radiate)
gives the actual source impedance

$$
Z_{bb}=\frac{\gamma_b}{\gamma_a}Z_{ab}
+\frac{j\eta kg}{2\pi}\int_0^a
 \frac{P_b(r)\left[P_b(r)-(\gamma_b/\gamma_a)P_a(r)\right]}
 {rJ_0(kr)^2}\,dr .
$$

This integral is evaluated only in the [research replay](compare.py).
It provides a second way to check the small difference $1-Q(b)$.
At full aperture the correction vanishes and the two voltage tests
coincide. Both identities assume ideal conducting disks with air between
them and $ka$ well below the first zero of $J_0$.

## An inexpensive check in the solver

The [installed check](../../../antsolve/solvers/axial/_feed.py) obtains the
same local work by propagating $\overline Q$ in radius. It needs one
additional trace of the existing solution and no extra field solve.

Set $x=kr$, $B=kb$, $A=ka$, $\gamma(x)=2J_1(x)/x$ and
$H_m=\sum_{i=1}^m 1/i$. The axial average satisfies
$Q''-Q'/x+Q=0$ on either side of the source boundary. The right-hand
side of the weak equation gives the jump $[Q']=-2/B$ at $B$ for 1 A.
Here primes mean derivatives in $x$. Two solutions with Wronskian
$-x$ are

$$
P(x)=x^2\gamma(x)/2,\qquad
R(x)=1+x^2 v(x)-P(x)\log x,\qquad
v(x)=\sum_{m\ge1}\frac{(-1/4)^m(1-2mH_m)x^{2m-2}}{(m!)^2}.
$$

Inside the source only $P$ is regular on the axis. The jump fixes the
outer solution to $C P(x)+\gamma(B)R(x)$. Eliminate $C$ between $B$ and
$A$ and substitute the voltage from Ampère's law. Write $d=b/a$,
$t=\gamma(B)/\gamma(A)$ and $u(x)=(1-\gamma(x))/x^2$. The result is

$$
Z_{bb}=tZ_{ab}+\frac{j\eta kg}{\pi}
\left[-\tfrac12\gamma(B)^2\log d
-u(B)(1-td^2)+\gamma(B)(v(B)-t v(A))\right].
$$

Compute $u,v$ directly by 15 terms of their series. Use the widest
available grid circle with $b<a\le$ the rod radius and $ka\le2$.
This keeps the series short and the voltage ratio well conditioned.
When no such circle exists, as for a full-face drive, only the
floating-point check applies.

The solver stops if the extra trace changes the voltage by more than
0.1%. It also stops if one machine epsilon in $Q$ near unity could
move the voltage that much, estimated as
$\epsilon_{\rm mach}|2g/(fb^2)|$. This allocates one tenth of the
1% comparison budget to local work. Passing still leaves exterior
mesh, absorption and material errors to check separately. Increasing
the physical source radius changes the model.
