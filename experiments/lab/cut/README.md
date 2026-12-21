# A new test on one piece of insulated wire

**Keep the feed connected. Strip the tip in steps.** The original
experiment leaves the launch and calibration uncertain. This proposed
test fixes a new geometry, makes absolute predictions and also tests
the changes in reflection in a way that cancels a common error at
the feed. No laboratory observations have been made for this test.

## Build and measure

Follow the [geometry and measurement plan](protocol.md), fixed before
the predictions at `32d87f1`. A pin rises 101.6 mm from the middle of
a 600 mm diameter metal disk. The coaxial centre conductor continues
as the pin. The cable dielectric continues as its insulation. Start
with the end faces flush. Remove plastic only, leaving successively
**0, 4, 12, 32 and 72 mm** of exposed metal. Keep the other dimensions
fixed. Photograph the cuts, check the pin position and repeat the
handling controls. Stop if the pin moves. A new or damaged launch
changes the problem.

Calibrate and describe the plane of the measurement. Save the actual
complex reflection of the **monopole** at 50 Ω, including measurements
at 600, 635, 675 and 700 MHz in every state. The [predictions](predictions.csv)
are referenced to the aperture. A sweep at the connector requires
the intervening network for an absolute comparison. Record its measured
parameters independently, including any impedance change. Reserve a
second copy of the raw connector measurements for the comparison below.

## Predictions before measurement

For the first 4 mm cut, the predicted magnitude of the *complex change*
in reflection at the aperture is 0.086, 0.089, 0.082 and 0.074 in
frequency order. Subtract the complex numbers before taking magnitude.
The [finite disk calculation](../screen/README.md) includes a straight
exposed outer shield below the disk. Power closes within 0.069% on
all 31 solves. At 635 MHz the largest change in reflection under mesh
refinement is $5.6\times10^{-6}$. Two meshes for the corresponding
infinite plane agree within $3.5\times10^{-7}$.

These checks concern numerical error. A seam at the coaxial aperture,
supporting structures, material dispersion, end shape, shield routing,
finite plate thickness and a nonconcentric jacket are possible physical
differences. Characterize the materials and dimensions of the actual
sample before interpreting a residual.

## A test that cancels an unknown fixed network

At **one frequency**, write $A,B,C$ for the complex reflections in
the 0, 12 and 72 mm states. For the other two readings $D$ compute

$$
H(D)=\frac{(D-A)(B-C)}{(D-C)(B-A)}.
$$

A fixed linear two-port or the standard [one-port analyzer error
model](https://coppermountaintech.com/help-cmtvna/1-port/one-port-error-model.html)
maps reflection $z$ to $T(z)=a+bz/(1-cz)$. Each difference
$T(u)-T(v)$ equals $b(u-v)/[(1-cu)(1-cv)]$. All factors cancel in
$H$. The network may even be different at different frequencies.
It must remain fixed between cuts at the same frequency. Direct
radiative coupling that changes with the cut can break this condition.

| MHz | $H$ for 4 mm | Bound | $H$ for 32 mm | Bound |
| ---: | ---: | ---: | ---: | ---: |
| 600 | 0.3518 + 0.0031j | 0.0153 | 3.7138 − 0.0886j | 0.1144 |
| 635 | 0.3496 + 0.0037j | 0.0143 | 3.7824 − 0.1110j | 0.1046 |
| 675 | 0.3468 + 0.0042j | 0.0149 | 3.8767 − 0.1382j | 0.1056 |
| 700 | 0.3449 + 0.0046j | 0.0163 | 3.9466 − 0.1578j | 0.1146 |

The bounds assume a disk of radius 0.001 around each of the four
simulated complex readings. For each difference use radius $e=0.002$.
A product $uv$ then has error at most $e(|u|+|v|+e)$. For numerator
and denominator $N,D'$ with corresponding bounds $d_N,d_D$, propagate
$(d_N+|H|d_D)/(|D'|-d_D)$. Closely spaced reference readings can
make this check useless. Recompute from the actual readings and
their uncertainty. The illustration carries no allowance for
fabrication differences.

A retrospective control illustrates the discrimination. If each
millimetre has the same effect on impedance, substituting the exposed
lengths directly gives **0.2941 and 4**. This also holds for a constant
change of admittance per millimetre. If the change in impedance
follows a fixed cosine current and radial polarization, use
$t+(101.6/\pi)\sin(\pi t/101.6)$ in place of exposed millimetres
$t$, from the integral of charge squared at the end. That gives
**0.2776 and 4.7626**. Both fall outside all eight illustrative
intervals. This comparison probes how the response changes as the cut
moves. Agreement leaves every common two-port error undetermined, so
keep the absolute calibration check.

## Run the comparison

Supply a CSV with header `MHz,tip_mm,s11_re,s11_im` and one row for
each of the 20 combinations per repeat. Use linear real and imaginary
parts. Additional frequencies are ignored. Specify your own upper
bound on the absolute complex reading error via `--radius`. For example,
if your instrument and repeatability measurements support 0.001, run

```sh
python -S -m experiments.lab.cut.compare measured.csv --radius 0.001
```

The largest absolute reflection discrepancy per frequency describes
the calibrated check. The two complex $H$ values and their differences
from the simulation test the changes. A discrepancy larger than the
bound needs investigation of geometry, calibration stability, the
environment and modeling errors. An invariant alone cannot specify
which one caused the difference.

For offline replay and fresh predictions, respectively, use

```sh
python -S -m experiments.lab.cut.compare
python -S -m unittest experiments.lab.cut.test_compare
python -m experiments.lab.cut.model fresh.csv
```

The last command needs the research environment with SciPy and
PyTorch. The [synthetic tests](test_compare.py) cover known
calibration transformations, a change in one state, perturbations
inside the assumed error disks and unresolved reference responses.
