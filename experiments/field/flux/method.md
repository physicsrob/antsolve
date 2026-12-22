# Projecting outgoing radiation from a meridian

The unknown is $Q=2\pi r H_\phi$ for cylindrical radius $r$ and Cartesian height $z$. It is even in $z$. All fields use peak phasors with $\exp(j\omega t)$. Write $s=\sin\theta$ and $\mu=\cos\theta$. The output $F_\theta$ is $R\exp(jkR)E_\theta$ as the spherical distance $R$ tends to infinity. Its phase origin is the centre of the dipole.

## A layer of vacuum suffices

Choose the observation azimuth zero. The scalar field $H_y=H_\phi\cos\phi$ obeys the Helmholtz equation in exterior vacuum. The outgoing scalar Green function is $\exp(-jkR)/(4\pi R)$. Applying Green's identity from an enclosing surface to infinity gives the far coefficient of $H_y$ as

$$
\frac{1}{4\pi}\oint
\left(H_y\,\partial_n e^{jk(sx+\mu z)}
 - e^{jk(sx+\mu z)}\partial_n H_y\right)\,dS,
$$

with the normal pointing out of the enclosed volume. The angular integral of $\cos\phi\exp(jksr\cos\phi)$ is $2\pi jJ_1(ksr)$. Combine the upper and lower halves and use $E_\theta=\eta H_\phi$ in the far zone. On the upper meridian only,

$$
F_\theta=\frac{j\eta}{2\pi}\int_\Gamma
  (Q\,\partial_n v-v\,\partial_n Q)\frac{dl}{r},
\qquad v=r J_1(ksr)\cos(k\mu z).
$$

The outer curve $\Gamma$ may lie anywhere in air between the antenna and the absorbing layer. In a finite element solution, $Q$ is continuous in air but its derivatives can jump at cell boundaries. Average this contour formula by taking $\chi=a(r)b(z)$, unity inside the smallest centred cylinder containing the model and zero at the start of coordinate stretching. Each transition is $1-10t^3+15t^4-6t^5$ in the fractional distance $0\le t\le 1$ across its air margin. Replace $\mathbf n\,dl$ by $-\nabla\chi\,dr\,dz$ to sum over the level curves of $\chi$. Integration by parts gives

$$
F_\theta=-\frac{j\eta}{2\pi}\iint Q
\left[\frac{2\nabla\chi\cdot\nabla v}{r}
+v\nabla\cdot\left(\frac{\nabla\chi}{r}\right)\right]dr\,dz.
$$

There are no boundary terms. Each taper has zero slope at its endpoints, the axis has $Q=O(r^2)$ and duplicated traces agree in the exterior air. This formula uses $Q$ itself and depends on neither the terminal normalization calculation nor the reported heat.

## Evaluation

The [installed projection](../../../antsolve/solvers/axial/_radiation.py) forms $A=F_\theta/s$ and returns $A(\mu n_x,\mu n_y,-s^2)$ for a unit direction $\mathbf n$. This gives exactly zero at both poles. Write $x=ksr$, $y=k\mu z$, and $B=J_1(x)/x$, with $B(0)=1/2$. After removing the overall factor $j\eta/(2\pi)$ the two kernels multiplying $Q$ in $A$ separate into products

$$
\begin{aligned}
-k[2a' J_0(x)+(r a''-a')B]&\ b\cos y,\\
a k r B&\ [2k\mu b'\sin y-b''\cos y].
\end{aligned}
$$

Integrate against the actual nodal basis by a $p+6$ point Gaussian rule per element of degree $p$, including the double zero of the radial basis at the axis. Evaluate both Bessel factors by averaging $\cos(x\cos\phi)$ with weights $1$ and $\sin^2\phi$ on a quadrant. The midpoint trapezoid with $N$ samples there cancels the nonconstant even Fourier harmonics below $4N$. We use $N=10+\lceil kr_{\rm air}/2\rceil$. All coefficients are independent of permittivity, so the field projection stays linear in the live complex tensor $Q$.

Integrate the pattern with Gauss–Legendre nodes on the positive half of the sphere,

$$
P_{\rm rad}=\frac{2\pi}{\eta}\int_0^1 (1-\mu^2)|A|^2\,d\mu.
$$

The phase of a source-pair contribution to intensity changes by at most $k(L|\Delta\mu|+2a_{\max}|\Delta s|)$ across an angular interval. Here $L$ and $a_{\max}$ bound the source length and radius. Reject a quadrature with any interval exceeding half a cycle, including the intervals to both endpoints. This screens for undersampling. Higher orders still matter for convergence checks.

## Checks by other routes

* [Independent field solvers](references.py) use a [spectral current expansion](../../galerkin/reference.md) for the bare tube and [surface integral equations](../../assembly/feed/method.md) for the rods and collar. For a 2 mm span use 96 and 192 odd modes with dimensionless spectral cutoff 16384 and the exact axial transform $\pi n J_n(x)/x$. For the rods integrate the fields of the electric and magnetic currents with 32 explicit azimuths per ring and 10 samples per surface panel, plus the impressed gap volume. Divide the 1 A result by each calculated impedance to get the field at 1 V.
* [Direct currents](independent.py) use the same solved $Q$ as the installed map, sampled only on the metal and inside the material. Integrate the exterior minus interior trace on the open tube, or exterior trace on each rod with radial currents $+Q$ at its gap face and $-Q$ at its outer tip. Add the uniform volume drive through the gap. The dielectric contributes $(1-1/\epsilon_r)(-\partial_z Q,\partial_r Q)$ to the radial and axial currents per meridian area. For an axial moment multiply by $sJ_0(ksr)\cos(k\mu z)$ and for a radial moment by $\mu J_1(ksr)\sin(k\mu z)$. Combine contributions on the upper half, double and multiply by $jk\eta/(4\pi)$.
* [Finite cylinders](independent.py) use the normal derivative of $Q$ directly. Each lateral surface and both end caps together give the real outward power $\Re\{j\eta/(2\pi k)\int_\Gamma Q^*\partial_n Q\,dl/r\}$. Here $\Gamma$ again covers the upper meridian only. This is sensitive to the interpolated slope at the chosen contour.
* [Exact point dipoles](../../../tests/axial/test_flux.py) provide analytic magnetic fields on the entire projection layer. Two in-phase sources at $\pm d$, each carrying axial current moment $M/2$, give $F_\theta=jk\eta Ms\cos(k\mu d)/(4\pi)$. With $d=0$ their total radiated power is $k^2\eta|M|^2/(12\pi)$. These checks avoid the finite element solve entirely.
