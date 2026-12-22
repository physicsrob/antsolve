# Integrating one pair of wire segments

Use the [ordered interaction in the research brief](../../research/galerkin-wire-integrals.md). All lengths below are in radians. There are three local functions $1,\sin x,\cos x-1$ on each segment. Compute the nine entries before multiplying by $i\eta/(4\pi)$, correcting the junction charges, averaging the two radius kernels and projecting onto the connected current basis.

## Keep the endpoints

Write $\Delta_s F=F(S)-F(-S)$ and define $\Delta_t$ similarly. The distributional derivative of a function supported on the receiving segment is

$$
Df=f' + f(-S)\delta_{-S}-f(S)\delta_S .
$$

Use the analogous $Dg$ on the source. With $p=\mathbf u\cdot\mathbf v$, integration by parts gives

$$
M(f,g)=p\iint fgG-\iint Df\,Dg\,G .
$$

Both integrals use $ds\,dt$, including the signed point masses in the second one. The product of the endpoint charges contributes $-\Delta_s\Delta_t(fgG)$. The local functions do not vanish at both ends. Any cancellation between neighboring wires comes later.

Evaluate the four endpoint products directly from $\mathbf d=\boldsymbol\delta+s\mathbf u-t\mathbf v$. At a joint, $\nabla_{\mathbf d}G=-(1+ir)e^{-ir}\mathbf d/r^3$. A displacement error of $10^{-17}$ with $a=0.0002$ can perturb a derivative by $1.25\times10^{-6}$ while leaving the matrix value essentially unchanged. This can happen when a perfectly ordinary bend is rotated in 3D.

`corner_green` recovers the low bits of the two products and two sums with a float64 split and compensated summation. This extra work is confined to the four corners. Differentiate the original Cartesian expression since the residual only corrects rounding. The regression test reintegrates the actual rotated inputs in extended precision. Rounding each input after a rotation can move the tips by a tiny amount, so just rotating the old derivatives would test a slightly different geometry.

## Parallel and antiparallel wires

First orient the source along the receiver. Reversing the source tangent also reverses the source coordinate. Transform the three resulting columns by $(-1,1,-1)$ when reversing it back.

Let $z=\boldsymbol\delta\cdot\mathbf u$, $\boldsymbol\delta_\perp=\boldsymbol\delta-z\mathbf u$, $b^2=|\boldsymbol\delta_\perp|^2+a^2$, $x=z+s-t$, $r=\sqrt{x^2+b^2}$ and $G=e^{-ir}/r$. Then $p=1$ and the original kernel becomes $G+G''$ with derivatives in $x$. For a harmonic $g$ with $g''=-g$, integrate twice in $t$ and once in $s$ to obtain

$$
M(f,g)=-\Delta_s\Delta_t[f g G]+\Delta_t\int(f'g-fg')G\,ds .
$$

For a constant source and a harmonic test, interchange the coordinates. In the constant-constant case use $P'=G$ and $Q'=P$. Then

$$
Q=xP-i(e^{-ir}-1),\qquad M(1,1)=-\Delta_s\Delta_t[Q+G].
$$

The added constant in $Q$ cancels exactly across corners. Computing $\cos r-1=-2\sin^2(r/2)$ before the subtraction preserves the tiny contribution from a short drive. With two harmonics the remaining integrand is a signed sine or cosine of $s-t$ times $G$. Linearity handles the constant in the third basis function. [parallel.py](../../antsolve/solvers/integrals/parallel.py) evaluates these expressions at four corners.

### Three scalar primitives

Set $w=\operatorname{asinh}(x/b)$. For the constant primitive write

$$
P=\sum_{j\ge0}\frac{(-i)^j}{j!}A_j,\quad
A_j=\int_0^x (y^2+b^2)^{(j-1)/2}dy.
$$

Use $A_0=w$, $A_1=x$ and $jA_j=x r^{j-1}+(j-1)b^2 A_{j-2}$. For the oscillatory primitives substitute $r\mp x$. The real logarithms reduce to $\pm w$ up to constants fixed for the pair. Define the entire function

$$
L(y)=\sum_{j\ge1}\frac{(-iy)^j}{j\,j!}.
$$

Then, with $C'=\cos(x-z)G$ and $D'=\sin(x-z)G$,

$$
C+iD=e^{-iz}[w-L(r-x)],\qquad C-iD=e^{iz}[w+L(r+x)].
$$

Combine the common logarithm analytically before subtracting the small terms. Neither a branch choice for a complex logarithm nor a sampled integral is needed. $C,D$ here are complex functions. $D$ as a scalar primitive is distinct from the derivative operator acting on $f,g$.

### The derivative at zero relative tilt

Rotating away from exact parallelism need not give zero slope. Allow either unit tangent to move. Continue to measure $x$ and $b$ in the receiver frame and write

$$
q=\boldsymbol\delta_\perp\cdot(\mathbf v-\mathbf u),\qquad
\Phi=G_r/r=-(1+ir)e^{-ir}/r^3 .
$$

To first order in relative angle $\theta$, $p=1+O(\theta^2)$ and the true squared distance is $x^2+b^2-2tq+O(\theta^2)$. The moving receiver frame already accounts for changes in $x$ and $b$. Thus the additional term in the matrix is $-qN(f,g)$ with

$$
N(f,g)=\iint (fg-Df\,Dg)\,t\Phi .
$$

The product is zero in value at alignment. Keeping it in the PyTorch expression supplies the missing first derivative. It does not supply an angular Hessian at alignment. For a nonzero relative angle the implementation uses quadrature.

To derive $N$, first remove the common corner product by defining $B=N+\Delta_s\Delta_t[fg\,t\Phi]$. For a harmonic $f$, use $\partial_t(t\Phi)=\Phi-t\partial_s\Phi$ in the integrated expression and integrate by parts in $s$. Similarly, for a harmonic $g$ integrate by parts in $t$. The two identities are

$$
\begin{aligned}
B&=\Delta_s\int(fg'-f'g)t\Phi\,dt + \iint f'g\Phi &&(f''=-f),\\
B&=\Delta_t\int(f'g-fg')t\Phi\,ds + \iint fg'\Phi &&(g''=-g).
\end{aligned}
$$

The sum of the two residual double integrals is $\Delta_s\int fg\Phi\,dt+\Delta_t\int fg\Phi\,ds$, because $(\partial_s+\partial_t)\Phi=0$. For two harmonics take the mean of the two identities. For one harmonic and one constant, the single surviving residual equals that sum.

For two constants define $F'=\Phi$, $Q_\Phi=xF-G$ and $R_\Phi=(x Q_\Phi-P)/2$. Then $Q_\Phi'=F$, $R_\Phi'=Q_\Phi$, and $B(1,1)=-\Delta_s\Delta_t[tQ_\Phi+R_\Phi]$. The extra primitives follow by differentiating $P$ in $b^2$ and integrating $x\Phi=G'$ by parts. With $\alpha=x-z$,

$$
\begin{aligned}
F&=-\frac{x}{b^2r}+\sum_{j\ge2}\frac{(-i)^j(j-1)}{j!} A_{j-2},\\
\int\cos\alpha\,\Phi\,dx&=-e^{-ir}[(x/r)\cos\alpha+i\sin\alpha]/b^2,\\
\int\sin\alpha\,\Phi\,dx&=e^{-ir}[i\cos\alpha-(x/r)\sin\alpha]/b^2,\\
\int x\cos\alpha\,\Phi\,dx&=G\cos\alpha+D,\qquad
\int x\sin\alpha\,\Phi\,dx=G\sin\alpha-C .
\end{aligned}
$$

These are the corner terms in `_tilt`. The implementation applies the correction $-qB$ to the terms left after removing the corner product. The Cartesian endpoint product already contains its own tilt derivative, so adding that part of $-qN$ again would count it twice. All formulas refer to the same receiver radius. They apply to the reduced free-space kernel.

## Nearby wires at an angle and short intervals

[quadrature.py](quadrature.py) uses the endpoint-inclusive weak form. On the shorter interval, at each test coordinate $s$, project the displacement $\mathbf d_0=\boldsymbol\delta+s\mathbf u$ onto the other axis. Write $z_0=\mathbf d_0\cdot\mathbf v$, $x=t-z_0$ and $b^2=|\mathbf d_0-z_0\mathbf v|^2+a^2$. Use the three primitives above with $z=-z_0$ so the phase is $t$. The potentials at this point are

$$
\int g G\,dt = \Delta_t(P,D,C-P),\qquad
\int Dg\,G\,dt = \Delta_t(0,C,-D)-\Delta_t(gG).
$$

Only a one-dimensional receiver quadrature remains. Add the receiver charges explicitly at $\pm S$. Interchanging the integration axes retains the original radius.

Bisect a receiver panel of half width $h$ if either of the following tests holds at its center.

* $h>0.6\,d_\text{tip}$, where $d_\text{tip}$ is the smaller endpoint distance including the radius in quadrature.
* $h\lVert\mathbf u-p\mathbf v\rVert>0.6 b$. This resolves the approach of the two supporting lines without dividing by a small angle.

Use 14 Gauss points per final panel. Freeze the fractional panel coordinates during differentiation. Both physical node positions and weights still scale with the segment length. This avoids differentiating a discrete choice of panel, including at a midpoint crossing.

## Separated pairs and electrical length

For smooth interactions the direct field avoids differencing nearly equal primitives. With $q_d=(\mathbf u\cdot\mathbf d)(\mathbf v\cdot\mathbf d)/R^2$, use the tensor-product Gauss rule on

$$
\frac{e^{-iR}}{R^3}\left[p(R^2-1)+q_d(3-R^2)+iR(3q_d-p)\right].
$$

Let $l=\max(S,T)$, $m=\min(S,T)$ and $d=\sqrt{|\boldsymbol\delta|^2+a^2}$. Apply the first row with $l\le c(d-m)$ and $l$ within the row's electrical length limit.

| Points per axis | $c$ | Largest half length in radians |
|---:|---:|---:|
| 4 | 0.04 | 0.11 |
| 6 | 0.14 | 0.30 |
| 9 | 0.30 | 0.35 |
| 14 | 0.50 | 0.35 |

[pairs.py](../../antsolve/solvers/integrals/pairs.py) first partitions longer intervals for integration only. For a piece centered at $x_0$, the rows $(1,0,0)$, $(\sin x_0,\cos x_0,\sin x_0)$ and $(\cos x_0-1,-\sin x_0,\cos x_0)$ map its local shapes to the original shapes. Multiply each submatrix by the two translation matrices and sum. No unknowns or physical contacts are introduced.

After the table, use endpoint evaluation only for exact parallel or antiparallel tangents with $m\ge0.01$ and $m\ge l/8$. Otherwise use the weak rule. This protects small entries of the $\cos x-1$ basis. The cutoffs are empirical and the rules on either side are checked independently. Discrete method selection is outside autograd.

For any pair left after the table, $d<m+2l$, so $r\le d+S+T<1.75$ and $r+|x|<3.5$. With degree 30 the absolute tail of $L$ is bounded by $3.5^{31}/(31\cdot31!\,(1-3.5/32))<3.3\times10^{-19}$. Analogous absolute tails of $P$ and $F$ are below $5\times10^{-26}$. The weak rule uses degree 32. These bounds concern the primitive series alone. They do not bound roundoff in endpoint differences, the quadrature error or the effect of an ill-conditioned system on the final impedance.

## Summing charges at a joint

Consider a single uniform wire with the segments ordered from one end to the other. Let $U_i$ map the global current coefficients to the three local functions of segment $i$. At each physical node $j$, form the row

$$
B_j=\sum_{i,\sigma:\,j=i+(1+\sigma)/2}\sigma\, f(\sigma S_i)^T U_i,\quad \sigma\in\{-1,+1\},
$$

where $f=(1,\sin x,\cos x-1)^T$. This chooses the opposite sign to $Df$ on both sides of the bilinear form. Every pair of coincident tips on this wire has the same scalar Green function $G(a)=e^{-ia}/a$. Their projected contribution, including the impedance prefactor, is

$$
-\frac{i\eta}{4\pi} G(a) B^H B .
$$

Thus we can defer the coincident charge products in each local matrix, then add this term to the projected matrix once. The factor $G(a)$ multiplies the signed current sums after cancellation. End nodes each have one incident tip and retain their full contribution. The equality also holds for discontinuous currents. [The test](../../tests/test_galerkin_integration.py) checks the complete matrix with arbitrary complex jumps as well as the continuous basis.

[The experiment](contacts.py) identifies coincident ends by their segment indices. It changes only the diagonal and first off-diagonal of the direct interaction. The image term stays intact. A common radius is essential to factoring out $G(a)$ this way.
