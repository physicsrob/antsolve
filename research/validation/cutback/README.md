# Separate the jacket from the ends

If an insulated dipole resonates too low, is the wave too slow along
its length, or does the end or the feed contribute extra capacitance?
One published experiment isolates the first question.

Tobias C. Schaich's [Cambridge thesis](https://www.repository.cam.ac.uk/items/5a3f6aaf-4793-45ea-8021-84b83f5ef334)
reports S₂₁ phase measurements with 60, 80 and 100 cm lines. The
[cutback experiment, Fig. 3.13 and Eq. 3.2.34](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content#page=63)
uses a single straight copper wire of radius 0.25 mm, either bare or
with PVC out to radius 0.54 mm. These are Sommerfeld and Goubau
surface waves on one conductor. There is no second wire to enforce a
differential mode.

For a forward wave the phase index $n' = \mathrm{Re}(\beta)/k_0$ is
the speed of light divided by the phase velocity. A fixed launcher phase
drops out when we subtract unwrapped phases at different lengths.
For the convention $e^{j\omega t-j\beta z}$ the change in transmission
phase is $-\mathrm{Re}(\beta)\Delta l$. A larger index indicates slower
propagation. Reflections or changed launches can still affect the slope.

## What the comparison says

We read the 15 marked error bars in **each** panel. The measurements
were visible before calculation. An independent cylindrical calculation
using Schaich's assumed material properties gives the following results.
It provides a reference for future solver work. This calculation does
not run Antsolve.

| Phase index | Measured at about 1.44 GHz | Calculated | Measured at about 14.52 GHz | Calculated | Mean absolute difference over 15 points |
|---|---:|---:|---:|---:|---:|
| Bare | 1.0029 | 1.0002 | 1.0030 | 1.0001 | 0.00221 |
| PVC | 1.0485 | 1.0445 | 1.0812 | 1.0803 | 0.00244 |
| PVC minus bare | 0.0457 | 0.0443 | 0.0782 | 0.0803 | 0.00145 |

The calculation is below the plotted center on **all 30 points**.
The mean signed errors are −0.00221 bare and −0.00244 coated.
Taking the difference leaves −0.00023 mean signed error, with a
worst absolute error of 0.00332. A common bias is plausible. The
observations alone cannot identify its cause. Do not subtract the bias
from another antenna.

14 bare points and all 15 coated points are within one plotted standard
deviation of their respective calculations. The bars describe scatter.
We have no covariance data, systematic length error or basis for treating
them as independent tolerances. The control with εᵣ = 2.54 increases
the coated mean absolute error to 0.00977. That control changes only
the real permittivity parameter to a value used in a
[related two-wire calculation](../modes/README.md). It does not determine
the composition of the PVC.

## Two independent pieces of evidence

[extract.py](extract.py) uses the **blue** paired error-bar strokes on PDF
page 63, ignoring the single legend stroke and the theoretical line. It
maps the marked ticks in each vector drawing to frequency and index and
checks every reported center against the blue curve to within 0.000005.
The two panels' digitized frequencies differ by less than 1 MHz at matched
bars. Pair them by position. The [bar readings](bars.csv) are our extraction
from the figure. The number of digits records the plotting geometry.
We had no raw phase exports for this experiment.

[reference.py](reference.py) matches the azimuthally symmetric TM wave
across cylindrical interfaces, extending the [coated-wire derivation,
Section 3.2.3](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content#page=53)
to finite conductivity. Take copper conductivity 58 MS/m and
$\epsilon_\mathrm{PVC}=3(1-0.01j)$, independent of frequency as in the
study. With $s=k_0 r$ and $n=\beta/k_0$, the continuous quantities
are $E_z$ and $P=\epsilon_r(dE_z/ds)/(\epsilon_r-n^2)$, proportional
to the azimuthal magnetic field. Use regular $I_0$ in copper, a
combination of $J_0,Y_0$ in the jacket and decaying $K_0$ in air.
Solve for continuity of $E_z/P$ at the outer radius. The root must
attenuate along the wire and decay transversely. The optional check
replaces the jacket's Bessel expansion by direct integration of
$dE_z/ds=(\epsilon_r-n^2)P/\epsilon_r$ and
$dP/ds=-\epsilon_r E_z-P/s$. The relative interface residual stayed
below $10^{-9}$ on all coated trials. The [predictions](reference.csv)
include imaginary parts for reproducibility. We have compared only
the **real** parts with this figure.

## How to use this in Antsolve

A finite jacketed-wire test should extract phase from several lengths
with the same physical launch and receive structures. Separate the
forward wave from reflections, then check the bare line, coated line
and their difference. Check dispersion before interpreting absolute
length. The existing [uniform pair comparison](../../../experiments/lab/guided/README.md)
follows a different mode. A correct single-wire phase slope would
still leave wire ends, the feed transition, common-mode conversion
and finite antenna radiation to test. The GHz measurements do not
specify the material in an HF cable.

From the checkout, use Poppler (`pdftocairo` 24.02.0 was tested) only for
re-extraction from the [original PDF](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content).
The second command needs NumPy and SciPy, and reads the saved bars.

~~~sh
python -S -m research.validation.cutback.extract path/to/thesis.pdf
python -m research.validation.cutback.reference --check
~~~
