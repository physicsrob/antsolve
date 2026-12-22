# Resistance at a skin-effect switch

**A 1 mm radius copper wire loses 0.642% of its calculated resistance
as frequency crosses 26.404505 MHz.** On a 1.12 m loop that step reaches
the feed as a 0.595% drop in input resistance. Both sides balance power
to within three parts per billion. The cause is the high-frequency
approximation in [ZINT](../../../antsolve/kernels/loads.py).

This tests the [conductor-loss proposal](../../../research/physics/conductor-loss.md).
The fixtures are synthetic. The study leaves both shipped solvers unchanged.
From the repository root use NumPy, PyTorch, SciPy and mpmath.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.loss.study --check
```

Add `--part wire`, `--part pair` or `--part loop` to run a single study.
[Equations and conventions](method.md) include the angular scattering
calculation, independent power checks and a compact approximation for a pair.

## One metre of solid wire

Hold conductivity at 58 MS/m. The argument $u$ is approximately
$\sqrt 2$ times radius over skin depth. At each switch $u_0$ compare
$u=u_0(1\pm h)$
for decreasing $h$, preserving the historical wavelength and constants.
Each step is the right value divided by the left value minus one.

| Law and switch | Resistance step at $10^{-5}$ | At $10^{-8}$ | At $10^{-12}$ | Reactance step at $10^{-12}$ |
|---|---:|---:|---:|---:|
| ZINT 8 at 139.660 kHz | +1.81e−5 | −1.01e−7 | −1.19e−7 | −3.04e−7 |
| Diffusion 8 | +1.82e−5 | +1.82e−8 | +1.82e−12 | +2.03e−12 |
| ZINT 110 at 26.4045 MHz | −6.40e−3 | −6.42e−3 | −6.42e−3 | +3.14e−5 |
| Diffusion 110 | +1.99e−5 | +1.99e−8 | +1.99e−12 | +2.00e−12 |

Above 110 ZINT drops the curvature term, about 1.37 mΩ/m here. Its
one-sided logarithmic resistance slopes in frequency, radius and conductivity
change from $(0.496776,-1.006449,-0.503224)$ to $(0.5,-1,-0.5)$.
At a switch, automatic differentiation follows the selected formula.
A finite difference across the step diverges as the interval shrinks.

[The differentiable prototype](solid.py) joins a
[continued fraction](https://dlmf.nist.gov/10.33.E1) to a
[large-argument series](https://dlmf.nist.gov/10.40.E1) over $32\le u\le48$. Against scaled Bessel functions,
maximum complex relative error was $3.34\times10^{-15}$ or less on 2,001 log
samples from $10^{-8}$ to $10^6$. All had positive resistance and reactance.
A separate 60-digit control checks 81 log samples and 12 points at and
beside the four branch boundaries. Each column below divides absolute error
by the reference impedance magnitude, including where a slope tends to zero.

| Maximum error | $Z'$ | $f\partial_f Z'$ | $a\partial_a Z'$ | $\sigma\partial_\sigma Z'$ |
|---|---:|---:|---:|---:|
| Shipped | 4.55e−3 | 1.56e−5 | 9.13e−3 | 4.56e−3 |
| Diffusion | 3.52e−16 | 6.06e−16 | 1.55e−15 | 7.52e−16 |

For [hollow wire](https://www.jpier.org/ac_api/download.php?id=10121503#page=3)
the wall matters. At $u=110$ a bore of $0.99a$ leaves
0.778 skin depths of metal. Resistance is 1.32481 times solid and
reactance is 0.51381 times solid. A bore of $0.9a$ leaves 7.78 skin
depths and both ratios are within $5\times10^{-7}$ of unity.

## What reaches the feed

[Drive a regular 16-gon](loop.py) in free space with 1 V peak across
the middle third of one 70 mm side. Each side has three equal intervals.
Antsolve refines them internally. Each entry uses the same physical feed
at the two frequencies $f_0(1\pm10^{-8})$, a span of 0.528 Hz. The
diffusion control replaces LD 5 by an equivalent distributed series
resistance and inductance at each frequency.

| Cuts per interval | LD 5 input R below → above (mΩ) | LD 5 change | Diffusion change |
|---:|---:|---:|---:|
| 1 | 278.3824 → 276.7258 | −0.595079% | +1.803e−6% |
| 2 | 278.3881 → 276.7315 | −0.595079% | +1.803e−6% |
| 4 | 278.3910 → 276.7343 | −0.595079% | +1.803e−6% |

On four cuts LD 5 heat drops from 3.165985 to 3.145666 µW while
radiation stays near 0.248431 µW. Diffusion gives 3.165985 µW of heat
on both sides to these digits. An independent line integral of heat and
a sphere integral of radiation recover accepted power within
$2.33\times10^{-9}$ relative across the twelve solves. This tests the
impact of the material law in the existing wire model. Joints, bends,
source hardware and measured power remain outside the comparison.

## Where scalar loss fails

For two equal long solid wires let $x=D/(2a)$ be separation in diameters
and $L$ be pair heating relative to two isolated wires at the same
current magnitudes. Differential currents oppose. Common currents are
in phase with a remote return. Slopes are per unit $x$ at fixed radius and skin depth.
[Published calculations](method.md#two-solid-parallel-conductors)
check both drives. The last column uses the
[perfect-conductor differential profile](../../../research/physics/close-conductors.md) as skin depth
tends to zero.

| $x$ | $u$ | $L$ differential | $dL/dx$ | $L$ common | $dL/dx$ | Differential limit |
|---:|---:|---:|---:|---:|---:|---:|
| 1.01 | 110 | 5.46835 | −151.013 | 1.32750 | −0.35256 | 7.12399 |
| 1.1 | 1 | 1.01307 | −0.02488 | 1.01284 | −0.02399 | 2.40040 |
| 1.1 | 8 | 1.74902 | −3.08656 | 1.26688 | −0.32587 | 2.40040 |
| 1.1 | 110 | 2.32938 | −9.36320 | 1.29701 | −0.32562 | 2.40040 |
| 2 | 110 | 1.15224 | −0.18877 | 1.11483 | −0.10531 | 1.15470 |

At $x=1.01, u=110$ the gap is only 1.56 skin depths. The limiting
slope is −350.918, over twice the finite-depth magnitude. A spacing
multiplier independent of drive also misses the common-mode result.

**Recommendation.** Evaluate the smooth isolated-wire law for Antsolve
while retaining ZINT for NEC-2 compatibility. For straight differential
pairs the [compact radius approximation](method.md#an-approximation-for-differential-pairs)
is a useful independent check. With eight reflection coefficients
its worst heating error was 0.024% and spacing slope error 0.51% on the
470 tested cases. Truncating the angular expansion at eight harmonics
gave 19.2% and 60.7% respectively. For general conductors retain angular
currents and compute voltage drop and heating from the same solution. Adding an
isolated skin load on top would double count loss. The next physical
test needs a measured loop with a documented cross section. In this
example the uncertainty in joint and fixture losses must be well below
the 1.66 mΩ difference at the feed.
