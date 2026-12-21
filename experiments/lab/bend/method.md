# The meridian energy and the exterior of the bend

Use the [fixed geometry and charge](protocol.md). The two angles are the position $\phi$ along the centreline and the position $\theta$ around the circular wire cross section. The prescribed charge varies with $\phi$ alone. The potential varies with both angles. This section describes [the solver](torus.py).

## Interior

Factor out $\cos(m\phi)$ and use $u=2\pi\epsilon_0 V(\phi=0)/\lambda$. At fixed $\rho$, let $\langle\cdot\rangle_\theta$ denote the full angular mean. With $r=R+\rho\cos\theta$, the interior bilinear form on the meridian is

$$
K(u,v)=\int_0^b\epsilon_r(\rho)
\left\langle \frac{\rho r}{R}
\left(u_\rho v_\rho + \frac{u_\theta v_\theta}{\rho^2}+
                  \frac{m^2uv}{r^2}\right)\right\rangle_\theta\,d\rho.
$$

The complete equation is $K(u,v)+B(u,v)=\langle r v/R\rangle_{\theta,\rho=a}$, where $B$ accounts for all exterior air. The work $g$ is this right-hand side evaluated at $v=u$. For real static charge the stored energy is

$$
W=(1+\delta_{m0})\frac{\lambda^2 R}{4\epsilon_0}g.
$$

Use cosines of $\ell\theta$ from $\ell=0$ to $L$. At the section centre all nonconstant coefficients vanish. Two degree-$p$ nodal elements on $[0,a]$ and $[a,b]$ share their interface value. Use Legendre–Gauss–Lobatto nodes, $p+8$ Gauss points per radial interval and $4L+32$ midpoint angles on the upper half. The Jacobian applies to both material and source. In particular the source weights at $a$ are $1,a/(2R),0,\ldots$ in this basis.

Independent checks include the jumps
$\partial_\rho u^- - \epsilon_r\partial_\rho u^+=1/a$ at $a$ and
$\epsilon_r\partial_\rho u^- - \partial_\rho u^+=0$ at $b$. Evaluate the derivatives of the two interpolants directly. The first cosine coefficient of inner bound charge, normalized like the free density, is recorded as `bound_h`. It comes from $a(\epsilon_r-1)\partial_\rho u(a^+,\theta)$. At fixed free charge differentiation of the symmetric linear system gives $dg/d\epsilon_r=-K_{\rm jacket}(u,u)/\epsilon_r$, checked by perturbations of $\pm0.001$.

## Air to infinity

Use [toroidal coordinates](https://dlmf.nist.gov/14.19.E1) adapted to the **outer** circle only. The inner circle has the same centre, so it would require a different focal length. Define $c=\sqrt{R^2-b^2}$, $d=\cosh\eta-\cos\xi$, $r=c\sinh\eta/d$, $z=c\sin\xi/d$. On the outer boundary $\cosh\eta=X=R/b$ and $\sinh\eta=S=c/b$.

The [exterior Dirichlet expansion, equations 38–39](https://doi.org/10.1007/s13324-023-00836-4) separates the regular branch of Laplace's equation. After removal of $\sqrt d$, each $\cos n\xi$ term continues into the exterior as

$$
\frac{P_{n-1/2}^{-m}(\cosh\eta)}
     {P_{n-1/2}^{-m}(X)} .
$$

The negative integer order selects a solution proportional to the regular positive-order function, with the normalization cancelling in the quotient. At the boundary write $w_u=u/\sqrt d$ and expand it with coefficients $w_{u,n}$ in the orthonormal mean-square basis $1,\sqrt{2}\cos\xi,\ldots$. Write $p_n$ for the logarithmic derivative of the radial factor with respect to $\eta$ at the boundary. The normal pointing **out of the air** is $(d/c)\partial_\eta$. Integrating its work and differentiating $\sqrt d$ gives

$$
B(u,v)=\frac{S^2}{X}
\left[\sum_{n=0}^\infty p_n w_{u,n}w_{v,n}
 + \frac{S}{2}\left\langle\frac{w_u w_v}{d}\right\rangle_\xi\right].
$$

This retains the full exterior without truncating space. Truncate the series at $N$ and integrate with $4(N+1)$ midpoint angles on $0<\xi<\pi$. Seed a recurrence for the ratio of adjacent Legendre functions with the [hypergeometric representation](https://dlmf.nist.gov/14.3.E6). Use the [degree recurrence and derivative](https://dlmf.nist.gov/14.10.E3) to avoid growing the functions themselves. Check the smallest eigenvalue of the resulting boundary matrix.

The reference orders $(p,L,N)$ are $(14,14,96)$. [Separate tests](refinement.csv) reduce one entry to 10, 9 or 32 respectively. The coarse case uses $(5,4,12)$.

## Two air checks

1. **Uniform sheet.** Integrate the [free-space Coulomb potential](vacuum.py). For a source at $\theta'$ let $D^2=4a^2\sin^2[(\theta-\theta')/2]$, $T=D^2+4rr'$, $q=D^2/T$. The azimuthal integral of $\cos(m\phi')$ over distance is $4K/\sqrt T$ for $m=0$ and $4[(1+q)K-2E]/[(1-q)\sqrt T]$ for $m=1$. Here $K,E$ are the complete elliptic integrals with parameter $1-q$. These expressions follow by substituting $\phi'/2$ and writing $\cos\phi'=1-2\sin^2(\phi'/2)$. Integrate against $r'\,d\theta'/(4\pi)$ using $\theta'-\theta=\pm\pi t^6$ to resolve the logarithmic singularity. Use 48 and 96 Gauss points per half and twice as many target angles.
2. **Bare equipotential sheet.** For $m=0$ set the entire surface potential to unity first. Adapt the exterior to radius $a$ and write $A_n$ for the ordinary cosine coefficients of $(X-\cos\xi)^{-1/2}$. As distance $s$ tends to infinity, $\sqrt d\sim\sqrt{2}c/s$. Match the coefficient of $1/s$ to the total free charge $2\pi R\lambda$. This gives

$$
g=\frac{\pi R}{\sqrt{2}\,c\displaystyle\sum_n A_n/P_{n-1/2}(X)} .
$$

Here $X=R/a$ and $c=\sqrt{R^2-a^2}$. Evaluate $P$ by [Laplace's integral](https://dlmf.nist.gov/14.12.E7) directly, without the recurrence, derivatives or meridian elements.

## Redistributing the charge

The [follow-up](relaxed.py) fixes the total charge in each differential centreline interval while permitting redistribution around its circular section. At the minimum of electrostatic energy, all points in a section have the same potential. Constrain all $\ell>0$ potential modes at $a$ to zero. Leave the mean potential free. Solve for the density $f=2\pi a\sigma_f(\phi=0)/\lambda$ by testing the reaction on the eliminated rows against the mass matrix with weight $1+a\cos\theta/R$. Verify the normalized total $f_0+af_1/(2R)=1$ and compare $f$ with the radial displacement jump. The recorded charge coefficient is $f_1$. Find extrema at both ends and all stationary points of the Chebyshev polynomial in $\cos\theta$.

Both air and loaded energies must decrease when charge is free to redistribute. Their difference can move in either direction. Check the local densities, first coefficient and scalar loading against a separate $(10,10,64)$ discretization. The comparison uses the same idealized geometry throughout.
