# Wire reactions with kernel controls and soil

The [weak integral](lines.md#integrate-the-four-edges-analytically) supplies the reduced wire reaction. This note describes the extra terms in [the Galerkin assembly](../../antsolve/solvers/integrals/assembly.py). The [numerical checks](paths.md) include independent evaluations of the combined operator.

## Coordinates and normalization

Lengths here are in **wavelengths**. The [reduced pair routine](../../antsolve/solvers/integrals/pairs.py) takes lengths in radians instead, so multiply those inputs by $K$ before calling it. Use $K=$ `NEC2.two_pi`, $A=$ `NEC2.field_scale` and $\eta=$ `NEC2.eta`. Keep the historical constants where they occur in the field equations. The $\pi$ in the reduced integral's normalization is mathematical pi.

Take a receiver at $\mathbf c_i+s\mathbf u$ and source at $\mathbf c_j+t\mathbf v$, with $|s|\le S$, $|t|\le T$ and unit tangents. The receiver radius is $a$ and the source radius is $b$. Write

$$
\begin{aligned}
\mathbf d &= \mathbf c_i-\mathbf c_j+s\mathbf u, &
z &= \mathbf d\cdot\mathbf v, &
p &= \mathbf u\cdot\mathbf v,\\
\mathbf w &= \mathbf d-z\mathbf v, &
\rho &= \sqrt{a^2+|\mathbf w|^2}, &
\beta &= \mathbf w\cdot\mathbf u/\rho .
\end{aligned}
$$

Then $z'=p$ and $\rho'=\beta$ along the receiver. The local columns are $g(t)=(1,\sin Kt,\cos Kt-1)^T$ and the same functions $f(s)$ on the receiver. Set $C=(1,0,-1)^T$, so $g''+K^2g=K^2 C$. Brackets mean value at the positive endpoint minus value at the negative endpoint.

For $L^2=(t-z)^2+R^2$ let $G=e^{-iKL}/L$. Define the [line moments](../../antsolve/solvers/integrals/source.py)

$$
(J_0,J_c,J_s)(z,R,T)=\int_{-T}^{T} G(1,\cos Kt,\sin Kt)\,dt .
$$

Use the short-interval [series and endpoint evaluations](../../antsolve/solvers/integrals/moments.py) for nearby sources and Gauss quadrature on well-separated ones. Internal partitions translate sine and cosine phases back to the source center. A partition never changes a physical end, kernel mask, source moment or mesh coefficient.

## Charge at a radius step

At a joint, the signed end charge and the distributed charge must refer to the same potential. For a point test the charge potential in the three local columns is

$$
\int Gg'(t)\,dt - [Gg(t)]_t
=K(0,J_c,-J_s)^T-[Gg(t)]_t .
$$

The [common junction routine](../../antsolve/solvers/integrals/assembly.py) takes the difference between this potential at the receiver's own radius and at the common joint radius. That allows cancellation of the conserved sum of end currents even for unequal radii. Open tips retain their charges. For the reduced kernel, average the corrected reaction with its ordinary transpose. Keep the ordered `EK`, `KH` and finite-soil contributions separate from that average. The final test by the trial coefficients uses their conjugate transpose.

## Extended thin-wire kernel

With `EK`, scale the ordinary reduced reaction by $4\pi K A/\eta$, then add the following correction. This matches the normalization in [the extended electric field](../../antsolve/kernels/electric.py).

At each receiver position let $R=\max(\rho,b)$, $\alpha=\min(\rho,b)^2/4$ and $q=K^2\alpha$. For $x=t-z$, use $G,L$ evaluated at $R$ and $G_0,L_0$ evaluated at $\rho$. The first two radial derivatives divided by their radial factors are

$$
H_1=\frac{1}{L}\frac{dG}{dL}=-\frac{1+iKL}{L^2}G,\qquad
H_2=\frac{1}{L}\frac{dH_1}{dL}=\frac{3(1+iKL)-(KL)^2}{L^4}G .
$$

At either source end replace the full extended terms by their differences from the ordinary terms,

$$
\begin{aligned}
\Delta F_z &= G-G_0+\alpha(R^2 H_2+2 H_1),\\
\Delta F_r &=
\begin{cases}
\alpha\rho H_2 & \rho\ge b,\\
\rho H_1/2-G_0/\rho & \rho<b ,
\end{cases}\\
\Delta U &=
\begin{cases}
-q\rho H_1 & \rho\ge b,\\
-\rho K^2G/2+iK e^{-iKL_0}/\rho & \rho<b .
\end{cases}
\end{aligned}
$$

In the outer branch $G-G_0$ vanishes exactly. The [implementation](../../antsolve/solvers/integrals/extended.py) omits this subtraction. Write $[\,\cdot\,]_{t,E}$ for the signed endpoint difference with each endpoint multiplied by its own extended-kernel flag. The line moment always contributes, independently of the flags.

$$
\begin{aligned}
B &= [g\,\Delta F_z]_{t,E},\\
D &= pK^2\big((1-q)J_0(z,R,T)-J_0(z,\rho,T)\big)C\\
&\quad+\left[(g-C)\beta\Delta U
-g'(p\Delta F_z+\beta x\Delta F_r)-C p q x H_1\right]_{t,E}.
\end{aligned}
$$

In the outer branch the potential difference reduces to $-q J_0$. The projected incremental field, with the sign of the tested reaction, is $i A (D-\partial_s B)$. This follows by differentiating $\Delta F_z$ using $x'=-p$ and $\rho'=\beta$ and collecting the remaining terms of the axial and radial fields. The [pointwise test](../../tests/test_galerkin_corrections.py) differentiates $B$ independently and compares all four combinations of end flags inside and outside the source cylinder.

Integrating the derivative by parts removes the third radial derivative. The correction to the ordered $3\times3$ reaction in ohms is

$$
i A\left(\int_{-S}^S (f D^T+f' B^T)\,ds-[fB^T]_s\right).
$$

Split the receiver where $\rho=b$. The trace $B$ is continuous through this exchange, so the two internal boundary terms cancel. Keep the actual end traces. An explicit `KH` cut can create a shorter interval of validity for this formula.

## Current-element cutoff

`KH` compares $|\mathbf d|^2+a^2$ with the squared cutoff. Intersect that sphere with the receiver, keeping the **original source center and length**. Use the wire reaction inside and the current element outside. For a receiver subinterval centered at $m$, lift the basis from the local coordinate $s-m$ by the angle-addition matrix in [`_translate`](../../antsolve/solvers/integrals/pairs.py).

The outer reaction factors into a receiver integral and a source moment. The latter is

$$
\int_{-T}^T g(t)\,dt = (2T,0,2\sin(KT)/K-2T)^T .
$$

For the former, interchange source and test in the reduced dyadic field, keep the physical receiver radius $a$ in the distance, and test the resulting line field at the old source center along $\mathbf v$. Multiply the result by $2\pi/K$ for the historical current-element normalization. For a receiver-dependent reflection tensor, evaluate the projected field at the receiver nodes directly.

## Images and quadrature boundaries

* A perfect plane mirrors the source center and direction and subtracts its full response.
* For `GN 0`, apply the point-dependent TE/TM reflection tensor to the test direction. The location, distance and source projection still use the physical directions. Clip at the screen rim, the axial convention, the extended-radius exchange and the cutoff.
* For `GN 2` use a [plane-wave integral](../solvers/default/spectrum.md) on elevated pairs. In the table branch subtract the constant reflection factor times the image reaction. Add the [soil correction](../../antsolve/solvers/integrals/soil.py) with the sign of the tested field. The table/Norton decision uses the squared distance to the unshifted image center, with boundary 0.95. The field sampler uses the same radius shift, interpolation coefficients, taper and Norton calculation as the field method. [Source quadrature](../../antsolve/solvers/integrals/table.py) clips at intersections with the spheres and cones where SOMNEC changes cubic stencil. This replaces the field method's ROM2 stopping decision.

For the outer integral, a new source panel can appear when an endpoint crosses a stencil boundary or when a stencil sphere touches the finite source. Off the image axis the displacement is perpendicular to the full source line. Its squared distance to any source point therefore increases by $a^2$. Solve the quadratic for each sphere at both ends and at the perpendicular foot, keeping the foot only when it lies on the segment. For a cone at elevation $\theta$, use $z^2 = (r^2+a^2)\sin^2\theta$ at each end to place extra receiver cuts. This uses the original height, so these cuts predict the crossing when the displacement has a vertical component. The source integral always finds the crossings on the actual displaced ray.

The [moving interval endpoints](../../antsolve/solvers/integrals/windows.py) stay in the derivative graph. Discrete choices of bisection depth do not. Only exactly repeated image displacements with identical tangents and dimensions can share a soil evaluation. Two wires that coincide in value can have different derivatives. Forward differentiation therefore keeps each pair separate. Reverse mode can share a detached value when the backward pass has each pair’s original coordinates.

For reverse differentiation with a fixed soil table, jobs above 512 ordered pairs recompute the soil correction in blocks of 128 pairs. The [backward pass](../../antsolve/solvers/integrals/differentiation.py) evaluates the vector–Jacobian product for a block and releases the sampled fields before starting the next one. Higher derivatives can keep these intermediates alive. Forward mode propagates its tangent through the original integral.

## Derivatives through parallelism

For ordinary reverse differentiation, the short moments and exactly parallel formula retain their analytical first variations. These formulas discard second-order terms. Applying a second forward derivative to the first prototype gave −31 Ω/mrad² at 0.5 mrad tilt in the sliding pair. Differencing the gradient gave +50.57 Ω/mrad².

[The derivative wrapper](../../antsolve/solvers/integrals/differentiation.py) recomputes the reaction with the full orientation dependence when PyTorch requests a derivative graph. It differentiates the series and uses graded edges at alignment, with at least 16 nodes per panel for the close reduced pairs. Forward-mode derivatives also use this expression so they can be nested. The primal value stays on the same integration rule. [The checks](../../tests/test_galerkin_paths.py) compare reverse, mixed and nested forward curvature with a finite difference of the slope at zero and 0.5 mrad. A bent feeder checks mixed derivatives with linked endpoints.
