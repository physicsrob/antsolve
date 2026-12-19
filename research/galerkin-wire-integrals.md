# Galerkin interaction of two straight wires at arbitrary orientations

Research an accurate, differentiable way to evaluate the following complex $3\times3$ interaction matrix. Derive analytical expressions wherever possible. If any terms still require quadrature, isolate them and give a stable method with an error estimate. Prioritize accuracy of both values and first derivatives, then speed at matched accuracy.

## Problem

Use the free-space reduced thin-wire kernel with $e^{+i\omega t}$ time convention. Multiply all physical lengths by the wavenumber $k=2\pi/\lambda$ before applying the equations below.

The receiving and source segments have unit tangents $\mathbf u,\mathbf v$ in 3D and positive half-lengths $S,T$. Let $\boldsymbol\delta$ be the receiving center minus the source center. Let $a>0$ be the receiving wire radius. Define

$$
\begin{aligned}
s&\in[-S,S],\qquad t\in[-T,T],\\
\mathbf d(s,t)&=\boldsymbol\delta+s\mathbf u-t\mathbf v,\\
R(s,t)&=\sqrt{\mathbf d\cdot\mathbf d+a^2},\qquad
G(s,t)=e^{-iR(s,t)}/R(s,t),\\
(f_0(x),f_1(x),f_2(x))&=(1,\sin x,\cos x-1).
\end{aligned}
$$

Compute all nine entries, including the constant and mixed terms,

$$
M_{mn}=\int_{-S}^{S}\!\int_{-T}^{T}
f_m(s) f_n(t)
\left[(\mathbf u\cdot\mathbf v)G(s,t)
-\frac{\partial^2 G(s,t)}{\partial s\,\partial t}\right]dt\,ds,
\qquad m,n\in\{0,1,2\}.
$$

This is one ordered segment pair before any impedance prefactor, reciprocal averaging or junction assembly. Retain every endpoint term when integrating by parts. Individual basis functions can be nonzero at either end.

## What to establish

* Give a derivation and implementable algorithm for arbitrary relative positions and orientations. Identify any special functions, branch choices and approximations.
* Verify all entries and their derivatives with respect to displacement, lengths, radius and rotations against independently converged numerical integration. Include close skew pairs, shared endpoints and the parallel and antiparallel limits. Check a tilt through exact parallelism with the centers fixed.
* Report errors in double precision, including absolute errors near zeros, and compare runtime with direct quadrature at comparable accuracy.

## Numerical check

Set $S=0.25$, $T=0.19$, $a=0.01$, $\boldsymbol\delta=(0.09,0.08,-0.04)$, $\mathbf u=(0,0,1)$ and $\mathbf v=(0.6,0,0.8)$. Rotate only the source tangent by setting $\mathbf v(\theta)=(\sin(\theta_0+\theta),0,\cos(\theta_0+\theta))$ with $\theta_0=\arctan(3/4)$. At $\theta=0$ the expected values are

$$
\begin{aligned}
M_{00}&\approx-8.47449773979-0.100662735003\,i,\\
M_{12}&\approx\phantom{-}0.00877100175497+1.85048851362\times10^{-7}\,i,\\
\frac{dM_{00}}{d\theta}&\approx\phantom{-}12.5197527186+0.07555413168\,i
\quad\text{per radian}.
\end{aligned}
$$
