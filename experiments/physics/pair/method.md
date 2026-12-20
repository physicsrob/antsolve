# How the transverse controls work

## Galerkin moments and images

In [section.py](section.py) the signed real drive vector $I$ sums to zero.
Cylinder $i$ has center $z_i$ in the complex plane and radius $a_i$.
Angles run counterclockwise from global $+x$. Brackets denote an angular
mean. For a traveling TEM wave the charge equals the axial current divided
by wave speed. Expand the normalized current as

$$
f_i(\phi)=I_i+2\Re\sum_{m\ge1} c_{im}e^{-jm\phi},\qquad
c_{im}=\langle f_i e^{jm\phi}\rangle .
$$

The real Galerkin matrix $G$ averages the product of test and trial functions
against $-\log|r-r'|$ over both angles. Neutrality removes the arbitrary
reference length. With fixed means and all angular shapes free, solve
$G_{ff}u_f=-G_{f0}I$. The full coefficient vector $u$ gives
$Z=I^TV/I_0=\eta_0 u^TGu/(2\pi)$ with $V$ the conductor voltages at drive
$I_0 I$. For equal metal surface resistance the loss factor is
$L=\frac{\sum_i\langle f_i^2\rangle/a_i}{\sum_i I_i^2/a_i}$.
This follows by integrating the squared current around each circumference
as in [Smith's proximity-effect study](https://doi.org/10.1063/1.1661474).

For one circle the mean, $2\cos m\phi$ and $2\sin m\phi$ have diagonal
entries $-\log a,1/m,1/m$. For different circles let $d=z_j-z_i$ and
$\beta=1$ for a mean or cosine, $\beta=\sqrt{-1}$ for a sine. Expanding the
mutual logarithm gives, when $m+n>0$,

$$
G_{im,jn}=\frac{(m+n-1)!}{m!n!}
\Re\left[\beta_m\beta_n (a_i/d)^m(-a_j/d)^n\right].
$$

Two means give $-\log|d|$. A Poisson profile
$P_w=(1-|w|^2)/|e^{j\phi}-w|^2$ has moments $w^m$.
The same expansion shows that its exterior potential is exactly that of
a mean point shifted to $z_i+a_iw$. For neighbor $j$ at distance $D$ use

$$
w=\frac{z_j-z_i}{D}e^{-\xi_i},\qquad
\cosh\xi_i=\frac{D^2+a_i^2-a_j^2}{2Da_i}.
$$

For the D mode subtract the mean and all moments through $p$, then divide by
$|w|^{p+1}$. At $p=1$ the resulting shape in facing coordinates is twice
[$B_q$ in the proposal](../../../research/physics/close-conductors.md).
Two tails on the same disk, before this division, have potential and
squared-current entries with $t=w\bar v$ given by

$$
\Re\left[-\log(1-t)-\sum_{m=1}^p t^m/m\right],\qquad
2\Re\frac{t^{p+1}}{1-t}.
$$

The tail interactions have no Fourier truncation. The prototype rejects
$|w|^{p+1}<10^{-4}$ to avoid large subtractive cancellation in a negligible
tail. Use ordinary Fourier terms at such spacings. Retain fixed edges,
order and image count while differentiating.

## A second shape for an equal-radius pair

In facing coordinates a line image at radius fraction $r_k$ on one wire
reflects inside the other at $r_{k+1}=1/(2x-r_k)$ with opposite sign.
Start at $r_0=0$. With both currents equal and a return tending to infinity,
the unit image distribution satisfies $\mu=2\delta_0-F\mu$ where $F$
moves each image to the reflected point. The center term preserves unit
mean. Iterating on $\mu-\delta_0$ yields the convergent differences

$$
c_m=\sum_{k\ge0}(-1)^k(r_k^m-r_{k+1}^m),\qquad
r_k=\frac{\sinh(k\xi)}{\sinh((k+1)\xi)},\quad \xi=\operatorname{acosh}x.
$$

C combines these Poisson images after removing the retained low orders.
Each wire has a separate C amplitude, free to vary at fixed D-mode
amplitude and fixed mean. At $x=1.1$ the in-phase skin factor on a member of the pair tends
to 1.299313, compared with 2.400397 differentially. A resolved F48 solve
with a third return at $(0,10^6)$ checks the cosine coefficients. Absolute
common-mode impedance has no finite limit as this return recedes.

The study uses 48 images for three-wire comparisons. Doubling that count
changed the reported F4+D+C observables by less than $3\times10^{-7}$
relative. At $x=1.001$ the remote-return cosine vector error is 0.47%
with 48 images and 0.0066% with 96. At large spacing C and D become almost
parallel. In the F0+D+C remote test at $x=5$ the shape condition number
after diagonal scaling was $1.91\times10^6$. Orthonormalizing the angular
functions in each disk's own potential energy by Cholesky reduced it to
1.021. This improves the solve and cannot restore digits lost in assembly.

## Independent checks

[reference.py](reference.py) imposes equipotential and prescribed total
charge directly on 255 points per circle. It uses pointwise distances
for all cross terms and the exact self logarithm for trigonometric
interpolation on an odd grid. At $x=1.01$ cluster nodes toward the first
gap by mapping the unit circle $u$ to $(u+w)/(1+wu)$ with real
$w=0.75,-0.75,0$. The unknown includes the angular Jacobian $J$.
The transformed self logarithm adds $-\tfrac12\log J$ at both points.
Spacing slopes use centered differences of step $10^{-4}(x-1)$.
On the three-wire cases, changing to 511 points, halving the step or
replacing collocation by F96 changed values by less than $10^{-10}$ and
slopes by less than $2\times10^{-6}$ relative.

[diagnostics.py](diagnostics.py) independently evaluates the tangential
electric field on the metal. Its reported residual is the surface $L^2$
norm relative to the normal field implied by the charge. At $x=1.01$
on the in-phase pair with off-axis return this falls from 13.6% for F1+D
to 0.635% for F4+D+C. The error in a specific output need not follow this
ratio.

For the electrostatic auxiliary problem, fixed-charge virtual work using
[the electric pressure](https://web.mit.edu/viz/EM/visualizations/coursenotes/modules/guide04.pdf#page=23)
gives another slope prediction. If $v_i$ is the outward normal displacement
per unit $x$, then $Z_x=-\eta_0/(2\pi)\sum_i\langle v_i f_i^2\rangle/a_i$.
Here the centers move at $-1,+1,0$ along the horizontal axis. This checks
the solved profile against the differentiated energy. Agreement by itself
can mislead. F8 on the differential pair at $x=1.01$ gives pressure and
automatic slopes agreeing within 1.33% while both miss by over 20%.
