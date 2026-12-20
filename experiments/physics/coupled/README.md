# How many angular currents does a finite pair need?

**Try two electrostatic shapes on each wire.** One concentrates current in
the gap. The other lets current flow around the outside of the pair. Give
each its own amplitude along the wire and its own charge distribution.
Together with the angular mean they reproduce both differential and common
excitation remarkably well on straight, open tubes. A free first cosine
helps near the drive and rims.

This is a finite 3D test of the [close-conductor proposal](../../../research/physics/close-conductors.md).
The [solver](pair.py) is independent of the package and builds on the
[axial spectral reference](../../galerkin/pair_reference.md). It solves the
electric field integral equation on both surfaces, including circumferential
currents, with a fixed physical source width. The electrostatic shapes are
trial functions. Excitation, propagation, end effects and radiation still
come from Maxwell's equations.

## What changes on a 10 m line?

Use the [open-line protocol](../../../compatibility/validation/README.md#open-two-wire-line).
The two open PEC tubes in air have diameter 2 mm, axial spacing $x$ in
diameters and opposite 1 V peak drives, each spread over the middle
10/401 m. Infer impedance from the differential admittance slope at
299.8 MHz using ±250 ppm. These are estimates of line impedance, distinct
from the driving-point impedance. The [results](evidence/lines.csv) use
$\eta=376.73$ Ω throughout.

| $x$ | Uniform | One cosine | Two shapes | Free harmonics | Two shapes, finer axial basis | Ideal TEM, same drive | Ideal TEM, point drive |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.1 | 95.24 | 63.79 | 53.59 | 53.59 | 53.38 | 53.39 | 53.19 |
| 2 | 167.42 | 159.38 | 159.06 | 159.06 | 158.46 | 158.51 | 157.93 |
| 5 | 277.93 | 276.72 | 276.71 | 276.71 | 275.64 | 275.92 | 274.90 |

All values are in ohms. The first four estimates share 64 axial basis
functions per amplitude. Free harmonics extend through order 16 at 1.1
diameters and 8 elsewhere. At 1.1 diameters the two shapes use 320
unknowns per symmetry class against 2,112. The spacing slopes at that
resolution are 109.79, 181.89, 263.59 and 263.59 Ω per unit $x$.
The two shapes agree with the free basis to better than 0.001% on both
estimates at all three spacings. The finer column uses 384 axial functions
at 1.1 diameters and 320 elsewhere. The largest change from 256 functions
is 0.018% in impedance and 0.020% in slope.

* **Angular resolution matters.** At 1.1 diameters and 256 axial functions
  the [denser quadrature check](evidence/audit.csv) gives 94.89 Ω uniform,
  63.56 Ω with one cosine and 53.39 Ω with either enriched space. This
  isolates the angular effect within one surface model. The
  [existing wire estimate](../../solvers/modern/README.md#closely-spaced-line)
  of 101.90 Ω also changes the kernel and axial approximation.
* **Drive width matters.** Increasing the active span from 24.94 to
  99.01 mm raises the fine 1.1-diameter estimate from 53.38 to 55.29 Ω.
  The [finite-drive TEM calculation](method.md#drive-width) accounts for
  nearly all of this change. On a 1 m line at five diameters, the surface
  solution falls 2.45 Ω below the same-drive TEM result. At 10 m the gap
  is 0.28 Ω. End and other 3D effects remain in that difference.

## Why keep the common shape?

The original proposal keeps a free first cosine and adds the higher
harmonics of the differential profile. This works very well on the
oppositely driven pair. With the drives in phase, it misses 8.36% of the
angular current in the middle of an arm. Replacing those two columns with
the differential and common electrostatic profiles keeps the same cost.

[Same-basis errors](evidence/local.csv) on a 1 m line at 1.1 diameters
compare against 16 free harmonics and 72 axial functions. The current
errors are relative RMS around the ring. The slope here is the complex
port admittance derivative with respect to $x$.

| Space beyond the mean | Differential slope | Common slope | Common current halfway along arm | Differential current 1 mm from rim |
|---|---:|---:|---:|---:|
| Two free cosines | 24.65% | 0.020% | 3.98% | 32.0% |
| First cosine + differential tail | 0.0021% | 2.59% | 8.36% | 0.32% |
| Both electrostatic shapes | 0.00055% | 0.0081% | 0.00016% | 0.89% |
| First cosine + both tails | 0.000066% | 0.0015% | 0.000025% | 0.070% |

These small differences measure compression at fixed resolution. Reducing
the free angular limit from 16 to 12 changes the differential current
halfway along the arm by 0.37%. [Axial refinement](evidence/ends.csv)
from 72 to 192 functions in the last space changes the differential
current at the center of the rectangular drive by 2.14%, and the port
admittance by 0.45%. Feed-point samples converge unevenly.

* The angular profile evolves near the end. The ideal differential TEM
  facing-to-mean ratio is 4.58 at $x=1.1$. The computed charge over the
  last 0.1 mm has ratio 2.58. Allowing the shape amplitudes to vary
  independently matters.
* Driving opposite voltages over unequal widths of 24.94 and 49.88 mm
  excites both symmetries. Integrated power is 524.38 nW differential
  and 0.133 nW common. Swapping the widths reverses the common current.
  The fixed geometry makes this a deliberately weak asymmetry.
* A separate far-field integral agrees with port work to within
  $4\times10^{-11}$ relative on the audited rows, including the uniform
  solution. Power balance alone cannot diagnose this missing physics.

## Scope and next experiment

Keep the spacing warning. These results cover equal, parallel open shells
and centered axial drives on continuous metal. They leave solid ends,
loss, contacts, real terminal hardware and broken azimuthal symmetry open.
Next, project low harmonics and both profiles into the [bent-tube
model](../../bends/methods.md) and repeat the unequal-arm doublet. Move
the edge of the enrichment region along each arm. Check the common
current, spacing derivatives and fields against free harmonics while
varying the number of ordinary sine and cosine modes.

See the [derivation, quadrature and checks](method.md). Run from the
repository root with NumPy and SciPy. The full study takes about 80 s
and under 0.5 GiB on the development host. Select a single table with
the optional flag shown below.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.coupled.test_pair
python -m experiments.physics.coupled.study /tmp/coupled
python -m experiments.physics.coupled.study /tmp/coupled --table local
~~~
