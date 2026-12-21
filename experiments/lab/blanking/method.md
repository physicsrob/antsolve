# Numerical details of the Figure 7 probes

## Current and drive

Reproduce the [open-tube control](../../physics/jacket/maxwell.py)
in metres with peak phasors $e^{j\omega t}$. The zero-thickness PEC
tube is open at both remote ends. The jacket extends from metal radius
$a$ to $b$ and runs the full length. Use a uniform imposed axial field
$-V/d$ on $|z|\le d/2$. Define $Q=2\pi rH_\phi$. On a sheet the current
paired with the drive is

$$
I=\frac{2}{d}\int_0^{d/2} [Q(a^+,z)-Q(a^-,z)]\,dz .
$$

For a solid rod with a surface magnetic drive, remove every volume
element inside the metal and let the flat tips be PEC. Drop the inner
trace from the formula. These are [surface drives](solid.py) with
continuous metal across the feed. A [physical gap](../../field/gap/method.md)
would require different source work.

The [meridian field equation](../../field/axial/method.md) uses
$Q$ as the continuous scalar in the air and dielectric. For unit voltage
let $D(v)=d^{-1}\int_0^{d/2}v(a,z)\,dz$ on the solid boundary. Solve

$$
\int\left(\frac{\partial_r v\,\partial_r Q}{\epsilon_z}
         +\frac{\partial_z v\,\partial_z Q}{\epsilon_r}
         -k^2v Q\right)\frac{dr\,dz}{r}
=\frac{2\pi jk}{\eta}D(v).
$$

Here $\epsilon_r$ and $\epsilon_z$ are the radial and axial relative
permittivities. The exact jacket uses 2.3 for both. The drive and the
current average use identical basis integrals. For a probe radius $s$
the change in magnetic circulation at the same $z$ is

$$
Q(s,z)-Q(a^+,z)=2\pi j\omega\int_a^s \epsilon_0 \epsilon_z(r,z)
 E_z(r,z)\,r\,dr .
$$

Thus a probe on a larger circle measures additional displacement
current. The five radii are $a$, $a+(b-a)/4$, $(a+b)/2$, $b$ and $2b$.
For each use the $z$ average, the value at $z=0$ and the value at the
drive edge $z=d/2$. The edge is a sampling test at a field discontinuity.
Only the average on the PEC itself is the paired work current here.

## Spatial probes

The [direct calculations](source.py) use the earlier meridian basis
integrals, complex coordinate stretching and quarter-plane symmetry.
The first graded edge step is 12 µm, growth is 2.5 and the largest
nominal interval is $L/(10\times0.435)$. The main source readings use
cubics. For the radial stress tests use quadratics outside the altered
region. Compare degrees two and three at $x=0.422578$ and 0.43222.
The largest complex admittance change on the averaged probes and all
source samples there is 0.020 mS rounded up.

In the [first stress test](solid.py) restrict $Q$ in the coating to
one, two or four linear radial elements by projecting the radial
matrices onto the corresponding nodal basis. Leave the angularly
symmetric material and axial discretization unchanged. In the second
test mark one radial shell of thickness $(b-a)/N$, $N=1,2,4$.
Use a concentric 50/50 laminate in that shell. Continuity of normal
displacement gives $1/\epsilon_r=(1+1/2.3)/2$. Continuity of tangential
field gives $\epsilon_z=(1+2.3)/2$. Place the shell against the metal
or against the outside. For $N=1$ the two placements coincide.
All shell boundaries coincide with mesh stations.

## Synthetic records

The [pilot](pilot.csv) and [fine](fine.csv) spectra use the 2 mm open
tube with degrees two and three, respectively. Time $u$ is in units of
$L/c$, frequency $x=fL/c$. The pilot period is 128 with 64 samples per
unit time. The fine period is 96 with 128 samples per unit time. Both
use spacing $1/\mathrm{period}$ in frequency up to $x=1.375$ and the
static open-circuit value $Y(0)=0$. Varying the period changes the
periodic images of the response as well as the frequency samples.

Set $w=1.5\times10^9 L/c$. The pulse centred at zero is
$\exp[-(wu)^2]$ with transform
$P(x)=\sqrt{\pi}\exp[-(\pi x/w)^2]/w$.
Multiply the positive-frequency [sweep](sweep.py) by $P$. Impose
conjugate symmetry and [invert both spectra](window.py). The reconstructed
voltage agrees with the Gaussian within $10^{-8}$ V throughout the test
interval. Integrate each sampled history from $u=-6$ to the chosen end
with trapezoidal endpoint weights and $\exp(-2\pi jxu)$. Divide the
current transform by the voltage transform. This evaluates arbitrary
frequencies between FFT bins.

For an additional check, weight both records by $\exp(-u/T)$ through
$u=40$. With an infinite record the ratio would be $Y(x-j/(2\pi T))$.
At the two anchor frequencies and $T=5,10,20$, [direct complex-frequency
solves](source.csv) and [weighted Fourier ratios](window.csv) differ by
at most 0.0022 mS. The longest unweighted fine record agrees with the
real-frequency solution to 0.022 mS over 21 frequencies. The largest
pilot-to-fine difference for the listed windows is 0.020 mS.

The [end-time test](stops.py) checks every eighth of a time unit from 5
through 40. Refine each zero with the direct sums and their frequency
derivatives. The largest correction to cubic interpolation is below
$2.5\times10^{-7}$ in $x$. Bound conductance throughout the near-peak
reading interval using 129 frequencies including both ends. Let $h$ be
their spacing. Between a sampled frequency and any point within $h/2$,
the change in the Fourier sum of $s$ is bounded by
$\delta_s=\pi h\sum |u s(u)|\Delta u$ with the same endpoint weights.
This follows from $|e^{j\theta}-1|\le|\theta|$. At each sample with
$Y=I/V$ the bound on $G$ in that neighbourhood is

$$
G\le \Re Y + \frac{\delta_I+|Y|\delta_V}{|V|-\delta_V}.
$$

The denominator is checked positive. The bound concerns interpolation
of each discrete record. The independently varied grids check numerical
sensitivity. The test makes no assertion about unsampled end times.

## Graph checks

Use [four-point local cubic interpolation](metrics.py) over
$0.395,0.400,\ldots,0.485$, augmented by the two anchors. Withholding
the anchors changes their predicted values by at most 0.010 mS across
the direct and synthetic traces. The [replay](check.py) computes the
range of each cubic over the horizontal allowance, including internal
extrema, and tests interval overlap with the vertical allowance. Counts
are diagnostics for the reconstructed traces, without probabilistic
interpretation. No two measurements at different abscissas are
combined into a complex sample.

For ideal zero $x_0$ and published interval $[l,h]$, a multiplicative
rescaling aligning the zeros maps the reading $x_p\pm\delta$ into
$[x_0(x_p-\delta)/h, x_0(x_p+\delta)/l]$. This calculation needs no
adjustment of wire or jacket dimensions.

## Stencil and phase

For one positive-speed characteristic in a homogeneous region, put
$\theta=2\pi/N$ and $w=\exp(-j\theta)$. The [paper's upwind
stencil, p. 4](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=4)
has symbol $D=(3-4w+w^2)/2$. A first-order upstream stencil gives
$D=1-w$. For Courant number $S=1/3$ the two-stage second-order
Runge–Kutta amplification is $A=1-SD+(SD)^2/2$.
The phase-speed ratio is $-\arg A/(S\theta)$, and the attenuation in
one exact wavelength is $-(N/S)\log|A|$ nepers.

| Points per wavelength | Order | Speed bias | Attenuation, Np |
| ---: | ---: | ---: | ---: |
| 20 | 2 | +3.38% | 0.0472 |
| 40 | 2 | +0.86% | 0.0060 |
| 80 | 2 | +0.22% | 0.00075 |
| 40 | 1 | −0.37% | 0.493 |

These are uniform travelling-wave tests. The first-order result assumes
that stencil everywhere, whereas the paper uses it near boundaries.
The coated antenna's points per wavelength, Courant numbers and field
distribution over stencils are unknown. Equating a plane-wave speed
bias directly to the 2.27% antenna shift would be unjustified.

For a timing offset, $I(t+\tau)$ multiplies the current transform by
$\exp(j2\pi f\tau)$. The smallest advance placing $Y$ on the positive
real axis at the published zero is $-\arg(Y)/(2\pi f)$. This is an
equivalent phase budget. The antenna paper provides no channel delay.
