# How much power reaches a sphere around an immersed dipole?

At 150 MHz in a uniform medium with $\epsilon_r=4$ and $\sigma=8$ mS/m,
**13.74% of the accepted power crosses a sphere of radius 0.80 m**.
At 0.35 m the fraction is 29.40%. Integrating the electric field in
the material between the spheres accounts for the difference.

This [uniform medium study](../../../research/physics/uniform-medium.md)
uses a 0.50 m long, 1 mm radius open conducting tube. The tube is
continuous through a centered 0.50/21 m span with a uniform applied field
of 1 V peak divided by the span. The port current is the mean axial
current there. The host fills the entire space on both sides of the
sheet. There are no caps, insulation, tank walls, physical feed gap or
loads. This experiment changes no solver or deck behavior.

| Conductivity (mS/m) | Input impedance (Ω) | Accepted (mW) | At 0.35 m (mW) | At 0.80 m (mW) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 42.602 + j25.009 | 8.72856 | 8.72856 | 8.72856 |
| 8 | 93.296 + j22.737 | 5.05881 | 1.48734 | 0.694850 |
| 80 | 136.65 + j78.43 | 2.75235 | 0.0169684 | 0.00008062 |

These are [256-mode results](evidence.md#open-cylinder-at-150-mhz)
at spectral cutoff 8192. At 8 mS/m, raising the mode count from 128 to
256 at cutoff 4096 moves impedance by 0.0014 Ω. Doubling the cutoff
at 256 modes moves it by 0.000005 Ω. At 80 mS/m the mode change is
0.0095 Ω. Use the differences to judge resolution. They give no rigorous
error bound.

## How to reproduce

Use Python with NumPy, PyTorch and SciPy. Run from the repository root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.immersion.study --check
python -m experiments.physics.immersion.study > /tmp/immersion.md
```

The focused checks include a comparison with the
[archived vacuum solution](../../galerkin/evidence/reference.csv) at
299.792458 MHz. Running without `--check` regenerates the
[tables](evidence.md). The two methods share the geometry, host and
exterior projection. They compute the reaction
matrices, source integrals and currents separately.

## Two current solutions

Use peak phasors $e^{j\omega t}$ and the [vacuum control's constants](../../galerkin/reference.md#formulation)
$c_0=299.8\times10^6$ m/s, $\eta_0=376.73$ Ω and
$\omega=6.283185308 f$. Set $\mu_0=\eta_0/c_0$,
$\epsilon_0=1/(\eta_0 c_0)$, $\epsilon_c=\epsilon_0\epsilon_r-j\sigma/\omega$,
$k=\omega\sqrt{\mu_0\epsilon_c}=\beta-j\alpha$, $\alpha\ge0$,
$\eta=\omega\mu_0/k$ and $G=e^{-jkR}/(4\pi R)$. All lengths are in metres.
The host is isotropic, passive and nonmagnetic with positive real permittivity.

**[Spatial integration](cylinder.py).** Expand the axial current in continuous
linear hats at spacing $d$, setting both tip currents to zero. This makes
the two endpoint terms at each internal cut cancel in integration by parts.
For center separation $md$ and unit hat $\Lambda(u)=\max(1-|u|,0)$,
let $C=\Lambda*\Lambda$. With $\bar G$ denoting the mean over ring azimuth,
the Galerkin entry is

$$
Z_m = \int_{-2}^2 \bar G\big(d(m+u)\big)
\left[j\omega\mu_0 d^2 C(u) - \frac{C''(u)}{j\omega\epsilon_c}\right]du .
$$

Integrate the static $1/R$ around the ring with a complete elliptic integral.
Use a fifth-power change of variable toward coincident rings, and Gauss
integration of $(e^{-jkR}-1)/R$. All propagation terms remain complex.
The derivative of current drives the scalar potential. Physical free
charge on a bare sheet satisfies $I'+(j\omega+\sigma/\epsilon)q=0$ away
from the drive, with $\epsilon=\epsilon_0\epsilon_r$.

**[Spectral calculation](spectral.py).** Retain the [vacuum reference's
global modes and tail subtraction](../../galerkin/reference.md#spectral-kernel).
Its basis captures square-root current decay at the rims. With half-length
$L$, radius $a$ and dimensionless axial wavenumber $q$, continue the
[ring transform](https://doi.org/10.2528/PIER05031701) as
$I_0(s)K_0(s)/(2\pi)$, $s=(a/L)\sqrt{q^2-(kL)^2}$. Take the root
with nonnegative real and imaginary parts. Below the lossless branch
point this gives the outgoing Hankel function for our time convention.
Replace the impedance prefactor by the complex $\eta$. This quadrature
requires $0<\beta L<8$ and was tested only over the ranges tabulated.

## What checks the fields?

The projection integrates $G I$, $\nabla G\,I'$ and $\nabla G\times\hat z\,I$
on the actual rings to obtain $E_r,E_\theta,H_\phi$. For a prescribed
triangular current with moment 1 A m, shrink the half-length $h$ and
radius $h/20$ together. Compare the complex fields and integrated power
at four radii from 0.025 to 1.5 m with
[Mirmoosa, Nordebo and Tretyakov, Eqs. 6–7](https://arxiv.org/pdf/1901.02777#page=2).
Halving the size reduces both [maximum relative errors](evidence.md#shrinking-prescribed-current)
by a factor of four. At $h=62.5$ µm they are below $1.3\times10^{-5}$
and $5.4\times10^{-9}$, respectively, across the three conductivities.

For the driven tube, integrate $P(r)=\frac12\int_{S_r}
\operatorname{Re}(E_\theta H_\phi^*)\,dA$. Independently integrate
$\frac12\sigma(|E_r|^2+|E_\theta|^2)$ over the spherical shell.
[Refining the surface and volume rules](evidence.md#shell-with-128-spectral-modes)
brings their discrepancy below $3\times10^{-11}$ of the shell loss at
orders 36, 36 and 18. At 8 mS/m the shell dissipates 0.79249 mW.
This check excludes all space inside 0.35 m. Indeed, 168 linear intervals
pass the shell check while missing the spectral reactance by 0.47 Ω.
At 1344 intervals the discrepancy falls to 0.070 Ω.

At positive conductivity the power reaching infinity vanishes. Even the
ratio of powers on finite spheres needs care. The leading far field
predicts $P(0.80)/P(0.35)\approx e^{-2\alpha(0.80-0.35)}$.

| σ (mS/m) | α (1/m) | Leading ratio | Full ratio | Excess relative to full |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 0.74818 | 0.50999 | 0.46718 | 9.16% |
| 80 | 5.61831 | 0.006368 | 0.004751 | 34.0% |

[A second check](study.py) integrates the leading intensity
$\frac12\operatorname{Re}(1/\eta)|F_\theta|^2 e^{-2\alpha r}$, where
$F_\theta$ is the far coefficient in volts from the phased current.
With 64 spectral modes, full flux exceeds this prediction by 14.7%
and 57.8% at 0.35 m, respectively. At 25.6 m the excess falls to
0.146% and 0.462%.

## Material and observation sensitivities

For $n=\sqrt{\epsilon_r}$ and zero conductivity, solve in vacuum at $nf$
and in the host at $f$. At fixed geometry and voltage, $Z=Z_0(nf)/n$.
Electric fields and gain agree, while currents, magnetic fields and
accepted power scale by $n$. The [largest relative error](evidence.md#lossless-scaling-on-84-intervals)
was below $8\times10^{-13}$ across four cases using the maximum norm for
each quantity. At 150 MHz this tests the factor of two against 300 MHz
in vacuum. It does not test any material or frequency dependence in loads.

Use PyTorch automatic differentiation (AD) through the direct matrix,
solve and exterior fields. At zero loss, a centered sweep in vacuum
frequency checks both parts of
$\partial_{\epsilon_r}Z=(nfZ_0'(nf)-Z_0(nf))/(2n^3)$.
The one-sided conductivity difference tends to
$-j\,\partial_{\epsilon_r}Z/(\omega\epsilon_0)$.
The [step table](evidence.md#relative-slope-errors-on-168-intervals)
uses fractional frequency increments and conductivity increments of
step times $\omega\epsilon_0\epsilon_r$ at zero loss.

Let $Q=P(0.80)/P_\mathrm{accepted}$. At 8 mS/m, centered finite
differences (FD) with fractional increments of $10^{-4}$ in each
material parameter agree with AD on 168 intervals within $10^{-8}$
relative for complex $Z$ and real $Q$. The [cross-method comparison](evidence.md#gradients-of-z-and-fraction-q-crossing-080-m)
shows a larger discretization effect. All conductivity derivatives
in this study are **per S/m**, including tables labeled in mS/m for
the evaluation point.

| Method | ∂Z/∂εr (Ω) | ∂Z/∂σ (Ω m/S) | ∂Q/∂εr | ∂Q/∂σ (m/S) |
| --- | ---: | ---: | ---: | ---: |
| AD, 672 intervals | −6.285 + j47.087 | 5642.80 + j753.20 | 0.062783 | −28.641 |
| FD, 256 modes | −6.260 + j47.088 | 5642.82 + j750.15 | 0.062787 | −28.652 |

Moving the sphere outward also lowers the captured fraction.
The direct derivative at 0.80 m is −0.21478 per metre on 672 intervals.
[The controls](controls.py) compare it to
$-\int_{S_r}\sigma |\mathbf E|^2\,dA/(2P_\mathrm{accepted})$.

## How much does the port matter?

[King and Harrison, Table 1, p. 377](https://nvlpubs.nist.gov/nistpubs/jres/64D/jresv64Dn4p365_A1b.pdf#page=13)
gives approximate calculations. The [four wet-earth entries](evidence.md#king-and-harrison-comparison-at-6-mhz)
were transcribed from the scan. Recompute $h=\pi/(2\beta)$ and $a=h/75$
in each medium at 6 MHz and $\epsilon_r=10$. Resistance rises and
reactance falls with conductivity for all three spans, as in the table.
At zero conductivity their 26.3 + j12.6 Ω differs from our
29.75 + j15.07 Ω at span $2a$. At 1 mS/m changing the span from $a$ to
$4a$ moves reactance from 5.22 to 8.38 Ω. The last mesh change at those
widths is below 0.04 Ω in complex impedance. Agreement at any one width
would give weak evidence about a physical feed.

Next, repeat the [resolved gap study](../../../research/physics/feeds.md)
in this host. Hold the span and terminal shapes fixed while refining the
rims and compare the change in **admittance** with conductivity. A bare
tube, insulated wire and actual feed can have different leakage paths.
