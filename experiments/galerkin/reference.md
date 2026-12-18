# Independent reference for the straight dipole

At **299.792458 MHz**, the spectral calculation gives **85.01334 + j49.35753 Ω**. Doubling the number of modes from 512 to 1024 changes the impedance by 50 µΩ. The two complex far fields for a 1 V peak drive are $0.369569+j0.547182$ V at 90° and $0.228030+j0.341115$ V at 45°, with the outgoing spherical wave factored out.

A useful warning comes from **550 MHz**. Eight modes give $1548.14+j364.66$ Ω. At 1024 modes the reactance has changed sign and the complex impedance has moved by **412.63 Ω**. Even the eight-mode result balances power to about $10^{-14}$ relative. A power check alone would miss this error.

## Scope

The object is an open cylindrical PEC sheet in free space, 0.5 m long along $z$ and 0.001 m in radius. We impose a uniform axial field of $1/w$ V/m over the middle $w=0.5/21$ m, zero elsewhere. The cylinder continues through the drive. This idealized port has no missing metal, end caps, transmission line or source hardware. The work current is the spatial average over the driven interval.

The calculation solves for the azimuthally uniform axial current on that cylinder. It shares the geometry, excitation, cylindrical kernel and Galerkin principle of the corresponding piecewise linear calculation. It uses a different current space, integration variable and singularity treatment. It calls no NEC or spatial wire-solver code. Agreement tests the numerical solution of this specific boundary-value problem. It gives no independent experimental evidence for the feed model or for bent wires and junctions.

## Evidence and resolution

Select `study=reference` from [reference.csv](evidence/reference.csv) for the finest ordinary solution at each frequency. The archived digits allow numerical comparisons. The two change columns indicate how many digits to trust. Both are absolute differences of **complex** impedances. The first compares 512 and 1024 modes. The second removes the leading rim term at 1024 modes.

| MHz | R (Ω) | X (Ω) | Basis change (Ω) | Rim change (Ω) | Accepted (mW) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 275 | 64.98142 | −29.75376 | 0.0000243 | 0.000423 | 6.360910 |
| 285 | 72.43820 | +2.27011 | 0.0000259 | 0.000441 | 6.895664 |
| 299.792458 | 85.01334 | +49.35753 | 0.0000502 | 0.000472 | 4.398713 |
| 525 | 1405.95279 | +444.83903 | 0.0198 | 0.00510 | 0.323269 |
| 550 | 1633.21867 | −39.10912 | 0.0254 | 0.00623 | 0.305968 |
| 575 | 1477.43844 | −577.48194 | 0.0251 | 0.00604 | 0.293572 |
| 600 | 1085.57250 | −850.22546 | 0.0198 | 0.00485 | 0.285474 |

The sign changes bracket resonance between 275 and 285 MHz and antiresonance between 525 and 550 MHz. The frequencies are fixed comparison points. No root finding or tuning went into the values.

Before solving, we expected the discontinuous edges of the drive to slow the convergence of reactance relative to the broadside field, with larger absolute impedance changes near antiresonance. We also expected good power balance even at low order. We sought changes below 0.02 Ω at the main frequency, below 0.1% in complex impedance across frequencies, and below 0.01% in each complex field. All checks below meet these goals.

| Control relative to `reference` | Largest ∣ΔZ∣ (Ω) | Largest relative ΔZ | Largest relative Δfield |
| --- | ---: | ---: | ---: |
| `basis`, 512 modes | 0.02545 | 1.59e−5 | 1.85e−13 |
| `rim`, 1024 modes with one constraint | 0.00623 | 6.09e−6 | 6.21e−6 |
| `tail`, cutoff 4096 | 0.000156 | 1.53e−7 | 1.55e−7 |
| `tail`, cutoff 8192 | 0.0000173 | 1.69e−8 | 1.72e−8 |
| `branch`, order 32 instead of 48 | 3.51e−11 | 2.57e−14 | 2.49e−14 |
| `panel`, order 20 instead of 16 | 6.79e−12 | 1.54e−14 | 1.55e−14 |

These are observed sensitivities, each rounded up. Relative changes use $|a-b|/|b|$ with the finest ordinary solution as $b$. We take the maximum across seven frequencies and both field angles independently of the impedance maximum. A practical comparison resolution is **0.001 Ω** through 299.792458 MHz, **0.03 Ω** at the four higher frequencies and **0.001%** in the specified fields. Those rounded scales cover the individual refinement checks. They carry no rigorous bound on the remaining error or model bias. The maximum relative mismatch between accepted and independently integrated radiated power over all 140 rows is below $1.4\times10^{-14}$.

## Formulation

Use peak phasors with $e^{j\omega t}$, $G=e^{-jkr}/(4\pi r)$, $\eta=376.73$ Ω and $k=6.283185308 f_{\mathrm{MHz}}/299.8$ in rad/m. Set $L=0.25$ m, $a=0.001$ m, $x=z/L$, $\rho=a/L$, $\kappa=kL$, $d=w/(2L)$ and $q$ equal to axial wavenumber times $L$.

The total current around a cross section is $I(x)=\sum c_n f_n(x)$ with $f_n=\cos(n\arcsin x)$ for $n=1,3,\ldots,2N-1$. The basis spans even Chebyshev polynomials of the second kind times $\sqrt{1-x^2}$, with alternating sign. Every member vanishes at the two open rims. Setting $t=\arcsin d$ gives the source projection

$$
b_n=\frac{1}{2d}\left[\frac{\sin((n-1)t)}{n-1}+\frac{\sin((n+1)t)}{n+1}\right],
\qquad Y=b^T c,\qquad Z_{\rm in}=1/Y.
$$

Use the limit $t$ for the first quotient at $n=1$. The `rim` control adds one homogeneous constraint, $\sum_n (-1)^{(n-1)/2}n c_n=0$. It cancels the leading square-root term at **both** ends by symmetry, leaving current of order distance to the rim raised to $3/2$ or higher. We impose the same restriction on the tests. There are $N-1$ free coefficients in this control and $N$ in the ordinary solve. It probes sensitivity to resolving the tips while holding the physical ends and drive fixed.

### Spectral kernel

With the transform $\int_{-1}^{1} f_n(x)e^{jqx}dx$, substitution of $x=\cos v$ and the Bessel recurrence give $\pi n J_n(q)/q$. Extend the current by zero outside the cylinder. Transform the axial convolution of the ring-averaged Green function, keeping the test functions supported on the finite cylinder. With $s=\rho\sqrt{|\kappa^2-q^2|}$ the transform is

$$
g(q)=
\begin{cases}
-jJ_0(s)H_0^{(2)}(s)/4 & q<\kappa,\\
I_0(s)K_0(s)/(2\pi) & q>\kappa.
\end{cases}
$$

[Fikioris and Valagiannopoulos (2005), pp. 287–288](https://doi.org/10.2528/PIER05031701) give these kernel transforms with the opposite time convention. We conjugate the propagating branch. Their infinite-antenna admittance and source models play no role here.

The weak axial electric-field equation gives $M c=b$ with

$$
M_{mn}=\frac{j\eta\pi mn}{\kappa}
\int_0^\infty J_m(q)J_n(q)
\left(\frac{\kappa^2}{q^2}-1\right)g(q)\,dq .
$$

The scalar factor multiplying the Bessel product has leading term $-1/(4\pi\rho q)$ at large $q$, from [DLMF 10.40.6](https://dlmf.nist.gov/10.40.E6). Subtract it at all $q$ and restore it analytically using [DLMF 10.22.55](https://dlmf.nist.gov/10.22.E55), $\int_0^\infty J_m J_n\,dq/q=\delta_{mn}/(2n)$ for the odd orders here. This gives a diagonal contribution $-j\eta n/(8\kappa\rho)$. Only the remainder is truncated. Its integrand at fixed orders is $O(q^{-4})$.

Use Gauss–Legendre quadrature on each side of $\kappa$ up to $q=8$, with distance from the branch point proportional to the fourth power of the integration variable. From 8 to 16384 use panels of width 8. The large-argument Bessel recurrence runs upward where $q\ge n$. SciPy evaluates the transition region directly. The optional tests compare this implementation to direct Bessel values over the full range.

### Radiation check

Reconstruct the axial current at midpoint angles $v$ with $x=\cos v$ using a sine transform. Integrate its spatial phase directly, with 16 circumferential samples on each ring. The recorded complex field in volts is $r e^{jkr}E_\theta$ with the phase origin at the dipole center. It evaluates

$$
F(\theta)=\frac{j\eta\kappa}{4\pi}\sin\theta\,
J_0(\kappa\rho\sin\theta)
\int_{-1}^{1} I(x)e^{j\kappa x\cos\theta}\,dx .
$$

The azimuthal field is zero by symmetry. Integrate $P_{\rm rad}=(\pi/\eta)\int_{-1}^1 |F(\arccos u)|^2du$ using 32 Gauss–Legendre points independently of matrix assembly. Compare with $P_{\rm acc}=\Re(Y)/2$. The broadside gain in dBi uses $2\pi |F(90°)|^2/(\eta P_{\rm acc})$.

## Reproduction

From the repository root, using the optional SciPy research environment for regeneration, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv-scipy/bin/python -m experiments.galerkin.reference > /tmp/galerkin-reference.csv
.venv-scipy/bin/python -m unittest tests.test_galerkin_reference
.venv/bin/python -m unittest tests.test_galerkin_reference
```

A full run takes about 50 seconds here on one CPU thread using NumPy 2.5.0 and SciPy 1.18.0. The ordinary environment audits the committed data and skips the three SciPy checks. Those additional tests verify the Bessel recurrence, source and radiation integrals and a live replay of the 32-mode solve with and without the rim constraint.
