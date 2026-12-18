# Closed ring control for curved surfaces

**The port can settle long before the current around the wire.** On the tightest ring a uniform cross-sectional current gives 54.65% too much reactance while balancing radiated and accepted power to within $3\times10^{-14}$ relative. Keeping four cosine harmonics reduces the reactance error to 0.00276%, yet the outer current magnitude is still 7.50% high.

This free-space calculation isolates curvature on a perfectly conducting toroidal sheet. Rotational symmetry eliminates the mesh along the loop. It provides [reference values](evidence/loop.csv) for a three-dimensional surface solver with the same geometry and distributed excitation. The ring has no ends, transition from straight to curved wire, branching junction or localized feed. Its angular resolution requirements apply to this control only.

## Results at 299.792458 MHz

The cross-section radius is 1 mm. The centerline radius is $R$. The current ratio compares magnitudes on the inner and outer sides of the bend at fixed drive. Input power uses a 1 V peak excitation.

| $R$ (mm) | Resistance (µΩ) | Reactance (Ω) | Inner / outer current | Input (nW) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 1.470299 | 2.89560019 | 20.1075 | 87.67958 |
| 5 | 152.651317 | 19.21360891 | 3.9692 | 206.75340 |
| 10 | 2866.297064 | 55.80459433 | 2.2277 | 460.20496 |

At $R=2$ mm, errors below compare each truncation to order 32. The last column gives the largest relative violation of the tangential electric field condition at 17 sampled rings, evaluated separately from the solve. Even where the outer current error grows from order 1 to 2, the sampled field error decreases.

| Highest harmonic | Reactance error | Outer current magnitude error | Sampled field error |
| ---: | ---: | ---: | ---: |
| 0 | 54.65% | 333.87% | 58.33% |
| 1 | 4.302% | 22.31% | 16.43% |
| 2 | 0.382% | 67.52% | 4.213% |
| 3 | 0.0329% | 23.06% | 1.084% |
| 4 | 0.00276% | 7.496% | 0.282% |
| 6 | 0.0000183% | 0.726% | 0.0194% |
| 8 | 0.000000116% | 0.0656% | 0.00136% |

At order 4 the outer current error falls to **0.0439%** for the 5 mm radius and **0.00132%** for 10 mm. Curvature makes a considerable difference even at fixed wire thickness.

## Independent calculation

Use $e^{j\omega t}$, $\eta=376.73$ Ω and $k=6.283185308f_{\mathrm{Hz}}/(299.8\times10^6)$. In cylindrical coordinates the surface lies at $\rho=R-a\cos\phi$, $z=a\sin\phi$, with $a=0.001$ m and $\phi=0$ on the inside. Drive in the positive azimuthal direction $\hat t$ around the $z$ axis with $\mathbf E_{\rm imp}=\hat t/(2\pi\rho)$, imposing 1 V on each ring.

Symmetry gives $\mathbf J=\hat t\, I(\phi)/(2\pi a)$ with $I(\phi)=\sum_{m=0}^M c_m\cos(m\phi)$. This surface current has zero divergence. With angle brackets denoting full-period averages and $b_m=\cos(m\phi)$, the drive projects to $\langle b_m\rangle=\delta_{m0}$. The work current is $c_0$ and $Z=1/c_0$. The table's `i0`, `i1` and `i2` store the unscaled complex coefficients in amperes. `inner_abs_a` and `outer_abs_a` store $|I(0)|$ and $|I(\pi)|$.

For azimuthal separation $\alpha$ along the loop set $g=2a|\sin((\phi-\phi')/2)|$, $d^2=g^2+4\rho\rho'\sin^2(\alpha/2)$. The Galerkin equation uses the vector potential alone. The factor $\cos\alpha$ is the dot product of the tangents.

$$
A_{mn}=j\pi\eta k\left\langle b_m\rho\rho'b'_n U\right\rangle_{\phi,\phi'},
\qquad U=\left\langle \cos\alpha\,e^{-jkd}/d\right\rangle_\alpha,
\qquad A c=(1,0,\ldots)^T .
$$

A reason the port can look accurate early follows directly from symmetry. For the same matrix and excitation $b$, let $e=c-c_M$ be the current correction from a nested truncation, padding $c_M$ with zeros. Galerkin orthogonality gives $c_M^T A e=0$. Since $A=A^T$, the admittance change is $b^T e=e^T A e$. This quadratic dependence can mask a sizeable linear change in a local field. The identity uses a transpose without conjugation and requires a common operator. It gives no positive error bound and need not hold for moved cuts or a changed physical shape.

### Integration around the loop

Set $D^2=g^2+4\rho\rho'$, $x=g^2/D^2$, $S_l=\langle(d/D)^{l-1}\rangle_\alpha$. After the change $t=(\pi-\alpha)/2$ on the half-period, $(d/D)^2=1-(1-x)\sin^2 t$. Hence $S_0,S_2$ are $2/\pi$ times the [complete elliptic integrals](https://dlmf.nist.gov/19.2.E8) $K,E$ of modulus $\sqrt{1-x}$. [SciPy's ellipkm1](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ellipkm1.html) uses $x$ directly, avoiding cancellation near coincidence. Also $S_1=1$ and $S_3=(1+x)/2$.

Integrating the derivative of $\sin t\cos t\,(d/D)^{l-1}$ between 0 and $\pi/2$ gives $(l+1)S_{l+2}=l(1+x)S_l-(l-1)x S_{l-2}$ for $l\ge2$. Expanding only the phase then gives

$$
U=\frac{1}{D(1-x)}
\sum_{l=0}^{\infty}\frac{(-jkD)^l}{l!}\left[(1+x)S_l-2S_{l+2}\right].
$$

The first-order term vanishes. We keep through degree 14 for $kD<0.139$. For the two remaining angles write $\phi=\psi+v$, $\phi'=\psi-v$. Integrate $\psi$ with 128 periodic nodes. Use $v=(\pi/2)u^6$ on $0<u<1$ with 192 Gauss–Legendre points to resolve the logarithm at zero. Transposition supplies negative $v$.

### Separate field checks

`probe_operator` integrates the unexpanded Green function directly without elliptic moments. It uses $\phi'-\phi=\pm\pi u^4$ and $\alpha/2=g\sinh t/(2\sqrt{\rho\rho'})$, with 160 and 96 Gauss points respectively. At 17 equally spaced $\phi$ from 0 to $\pi$, `sampled_defect_v` records the largest $|1+2\pi\rho E_{\rm induced,t}|$ in volts. Each value equals the relative tangential field error numerically for this 1 V drive. Sampling cannot bound the peak between probes.

The [azimuthal phase integral](https://dlmf.nist.gov/10.9.E2) gives the outgoing far field at $u=\cos\theta$,

$$
F(u)=r e^{jkr}E_{\rm azimuth}
=\frac{\eta k}{2}\left\langle\rho I(\phi)J_1(k\rho\sqrt{1-u^2})\cos(kzu)\right\rangle_\phi .
$$

`e90` records $F(0)$ in volts. Radiation uses 128 cross-section samples and 24 Gauss points for $(\pi/\eta)\int_{-1}^1|F(u)|^2du$. Compare to $\Re(c_0)/2$.

## Resolution and reproduction

At each radius `study=reference` uses $M=32$. `basis` varies $M$ and the remaining rows vary one integration parameter at a time. Comparing order 24, 80 or 96 mean nodes, 112 or 144 difference nodes, and degree 8 or 10 separately against the reference gives relative changes below $6\times10^{-11}$ in resistance, reactance and both local current magnitudes. The [tests](test_loop.py) also solve directly by collocation at 33 rings with different quadrature. Here the largest coefficient difference normalized to $|c_0|$ was below $4\times10^{-14}$ and the resistance changed by under $6\times10^{-10}$ relative. These are numerical consistency checks for an idealized boundary condition.

From the repository root, using the optional SciPy research environment, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv-scipy/bin/python -m experiments.bends.loop > /tmp/loop.csv
.venv-scipy/bin/python -m unittest experiments.bends.test_loop
```

The [calculation](loop.py) takes about one second here. The ordinary NumPy environment runs two evidence tests and skips four SciPy checks.
