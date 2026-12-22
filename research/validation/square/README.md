# A monopole on Mann’s 1.22 m square screen

**The finite square cut mean absolute resistance error from 13.46 to
2.10 Ω over twelve lengths.** For the six shortest rods the error fell
from 2.28 to 1.02 Ω. For the four longest it fell from 33.09 to 4.31 Ω.
The square still overpredicts all four long-rod resistances. The largest
miss is 6.31 Ω at 803 mm.

The [finite wire controls](wire.md) also give NEC-2 and OpenNEC the
1.22 m square outline. Mean error falls from 13.94 Ω on the infinite
plane to 5.55 and 5.56 Ω respectively. Both grid models miss the 1%
power criterion on ten rods.

This comparison supplies the measured frequency. The
[resonance study](../resonance/README.md) instead predicts frequency
from dimensions and separately solves for a cut at a target frequency.
The [feed study](../feedstudy/york.md) changes the exposed pin under the
shortest tube while keeping its tip at 74 mm.

![Measured resistance and predictions above the power fraction radiated below the sheet. The square follows the measured drop beyond 346 mm.](comparison.svg)

Lines join the twelve individual calculations to guide the eye.

## What is being compared

[Mann, University of York (1993), Table 2.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
gives the measured resonance of each 6.35 mm diameter rod above a
square aluminium sheet. Use the [reported frequencies](../york/table.csv)
as inputs. Mann doubled the measured monopole impedance to give an
equivalent dipole value. The table below follows that convention for
every impedance in ohms.

|Height, mm|MHz|Measured R|Infinite R|Square R|Square X|Power below sheet|
|---:|---:|---:|---:|---:|---:|---:|
|74|886.73|64.30|64.88|63.83|−16.12|13.2%|
|109|622.00|67.84|69.50|66.00|−6.59|16.4%|
|151|451.87|66.62|68.98|67.52|−3.41|20.7%|
|192|363.13|70.26|72.90|69.20|−4.29|19.8%|
|243|284.06|70.95|69.19|71.02|−4.30|25.8%|
|295|238.89|78.11|73.40|79.92|−3.79|21.5%|
|346|199.74|78.21|67.93|78.24|+2.42|31.7%|
|398|171.85|59.86|65.07|58.10|−4.59|41.2%|
|499|139.25|46.12|67.85|46.92|−5.62|47.2%|
|601|117.76|39.01|71.60|44.23|−2.62|48.8%|
|702|102.64|39.05|75.63|43.95|+2.63|49.4%|
|803|91.22|38.17|79.64|44.48|+8.26|49.6%|

The [infinite-plane values](../expanded/rods-default.csv) use Antsolve’s
round image dipole. The [square calculations](predictions.csv) use
Antsolve’s triangular surface equation with an open-ended tube, a shared
current path into the sheet and radiation into free space on both sides.
At 91.22 MHz the side of the sheet spans only 0.37 wavelengths and
nearly half the accepted power radiates below it. At 886.73 MHz the
same sheet spans 3.61 wavelengths.

The square gives a closer resistance on eleven rods. At 109 mm the
absolute error grows by 0.18 Ω. Mean absolute reactance at the measured
zero crossings falls from 11.22 Ω with the image dipole to 5.39 Ω with
the square. The 74 mm example shows why resistance alone can mislead.
Its resistance error is 0.47 Ω but the calculated reactance is −16.12 Ω.
This comparison cannot establish resonance frequency accuracy. The rods
had a 1 mm cut-length tolerance. No length, frequency, drive width or
impedance was adjusted for agreement.

## What remains uncertain

Mann describes a BNC bulkhead under the sheet. The [model](model.py)
uses the base of the tube as an ideal voltage source and leaves the
connector transition, cable and metal losses unresolved. It uses half
the physical width of the [report’s image drive](../expanded/rods.py).
Halving and doubling that base span on the same mesh move the complex
impedance by up to 1.65 and 2.08 Ω, both at 74 mm. Those trials show the
sensitivity to drive width within this model. They give no error bound
for the real connector.

The [pilot calculations](controls.csv) used a flat cap before a
[source check](protocol.md#choice-of-tube-end) identified the tubular
arms. On the coarse square, closing the tip shifts the complex impedance
by 2.30, 0.89 and 0.41 Ω at 74, 295 and 803 mm respectively.

## How much does the outline matter?

The [matched controls](controls.csv) keep the open tube, drive, center
mesh, sheet area and solver fixed. They move the outer sheet vertices
to form a polygon approximating a disk. The table gives mean absolute
resistance errors in ohms. The [earlier disk study](../york/README.md)
also changed the feed, tube end and numerical method.

| Model | 74–295 mm, six rods | 499–803 mm, four rods | All twelve |
|---|---:|---:|---:|
| Infinite plane, image dipole | 2.28 | 33.09 | 13.46 |
| Square, nominal grid | 1.02 | 4.31 | 2.10 |
| Square, coarse grid | 1.06 | 4.17 | 2.12 |
| Equal-area disk, matched coarse grid | 7.31 | 3.78 | 6.10 |
| Earlier disk with coaxial aperture | 7.34 | 3.88 | 5.99 |

The square accounts for much of the difference on the short rods.
At 295 mm the disk raises the coarse resistance by 13.86 Ω and the
reactance by 11.52 Ω. This was the largest resistance shift, so we also
checked the disk on the nominal grid. It gave 94.13 + j7.47 Ω against
79.92 − j3.79 Ω on the square. The measured resistance was 78.11 Ω.
At 243 mm the main change on the coarse grid was in reactance, with a
shift of +4.56 − j17.51 Ω.

For the four longest rods the disk gives a slightly smaller mean
resistance error. A circular rim has a common distance from the feed.
Points along a square boundary have different return phases. The
calculation solves for currents on the whole sheet without fitting an
edge reflection coefficient.

## Numerical checks

The [grid comparison](method.md#geometry-checks) changes the sheet,
tube and end resolutions together. From coarse to nominal the largest
resistance shift was 0.343 Ω at 398 mm. Only the 243 mm rod exceeded
0.5 Ω in complex impedance change (+0.251 − j0.435 Ω, magnitude
0.502 Ω). Refining that case again changed the impedance by
+0.075 + j0.038 Ω, a magnitude of 0.084 Ω. Separately, increasing the
integration orders on the 295 mm coarse square changed the impedance
by 7.29 × 10⁻⁷ Ω.

A [symmetry reduction](method.md#symmetry-and-the-matrix) includes all
eight sectors of the screen in the interaction matrix and stores one
sector of current unknowns. An unrestricted Antsolve solve checks it on
a small mesh. On the twelve nominal grids, across three drive widths,
the relative linear residual stayed below 2.07 × 10⁻¹². The difference
between radiated and accepted power divided by accepted power stayed
below 7.39 × 10⁻¹¹. The largest relative difference in the transmit
and receive test from below the sheet was 2.20 × 10⁻¹⁰.
Across all 45 records including controls, the relative power and
reciprocity discrepancies stayed below 1.12 × 10⁻⁹ and 4.58 × 10⁻⁹,
respectively. [The protocol](protocol.md) separates those consistency
checks from changes under refinement.

## Reproduce

Run the [checker](check.py) from the checkout with standard Python.
It verifies frequencies, drive widths, passive inputs, numerical tests
and the number of independent edge currents. The first command scores
the twelve nominal predictions. The unit tests also read the controls.

~~~sh
python -S -m research.validation.square.check --nominal
python -S -m unittest research.validation.square.test_check
python -S -m research.validation.square.plot
~~~

For a new solve use NumPy, SciPy, PyTorch and a C++17 compiler.
The first command below exercises the unrestricted comparison. The
second solves one height. The [calculation](predict.py) writes a CSV
to standard output.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest research.validation.square.test_model
python -m research.validation.square.predict --case square --height 295
~~~

To use the same antenna with all coefficients free, construct the full
port and pass it to the installed surface solver. Start with a small
grid. Full matrices for the largest screens have a much higher memory
cost than the sector calculation.

~~~python
from antsolve import Antsolve
from research.validation.square.model import geometry, grid

h = 0.295
mhz = 238.89
port, width = geometry(h, grid(h, mhz, 0))
solution = DefaultSolver().solve_surfaces(port, frequency_hz=mhz * 1e6)
print(2 * solution.impedance.item())
~~~

To repeat the archived cases use the same environment. The first command
checks the stored records alone. The last also checks that the new
solutions reproduce the three complex impedances to 0.00001 Ω and the
power fraction to 0.000001. The pilot impedances and fractions were
transcribed from console output to six decimals.

~~~sh
python -S -m research.validation.square.check
mkdir -p .build
python -m research.validation.square.predict > .build/square.csv
python -S -m research.validation.square.check .build/square.csv
~~~

The twelve nominal solutions took 9 min 05 s elapsed (217 CPU seconds).
The 24 matched coarse calculations took 1 min 16 s (56 CPU seconds).
The two targeted refinements took 44 s (32 CPU seconds).
Each used one worker with other studies running concurrently and thermal
limits in effect. Time waiting in the job queue is excluded.
