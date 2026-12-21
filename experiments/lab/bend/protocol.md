# Finite curvature at fixed free charge

Test a smooth circular bend with a concentric jacket. In cylindrical coordinates $(r,\phi,z)$ about the loop axis, use $r=R+\rho\cos\theta$, $z=\rho\sin\theta$. Thus $\theta=0$ is on the outside of the bend. Set the length unit to $a=1$. Prescribe

$$
\sigma_f(\rho=a)=\frac{\lambda}{2\pi a}\cos(m\phi)
$$

with $\lambda=1$. Keep the interior $\rho<a$ and exterior $\rho>b$ in air. The only dielectric layer is $a<\rho<b$ with $b=2$ and relative permittivity 2.3 for loaded, 1 for air. Require a potential decaying to zero at infinity. This is a prescribed charge test. Its angular variation is allowed and there is no equipotential condition on the surface.

## Blind comparison

Use $m=1$ and $R=4,8,16,32$. Write $V=(\lambda/2\pi\epsilon_0)u(\rho,\theta)\cos(m\phi)$. For each permittivity report

$$
g=\int_0^{2\pi}u(a,\theta)\left(1+\frac{a\cos\theta}{R}\right)\frac{d\theta}{2\pi},
\qquad
h=\int_0^{2\pi}u(a,\theta)\cos\theta\,\frac{d\theta}{\pi}.
$$

Report dielectric loading $D=g_{\rm air}-g_{\rm loaded}$. Keep the actual sheet area factor only in $g$. Save results before exchanging values with the independent three-dimensional calculation.

## Checks on the reference

* Use a conforming meridian Galerkin solve in the core and jacket. Match it to decaying exterior toroidal harmonics. Vary interior and exterior resolution. Aim for absolute changes below $10^{-8}$ in $g,h,D$.
* Check the air potentials by direct integration of free-space Coulomb interactions. Aim for absolute agreement within $10^{-8}$ in both coefficients.
* Check positive energy, linear-system residual, both displacement jumps and the energy derivative with respect to permittivity. Aim for jump errors below $10^{-6}$ of the imposed surface charge and relative derivative agreement within $10^{-5}$.
* Compare the dielectric change to the straight cylindrical result at axial wavenumber $m/R$, and to its zero-wavenumber limit. Include a separate $m=0$ series to isolate curvature at uniform line charge. These are model comparisons. No curvature approximation enters the reference.
