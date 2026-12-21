# Driving a real gap between flat-ended rods

A gap width alone leaves the feed unspecified. On a 500 mm dipole,
changing the radius of the current crossing a 2 mm gap from 0.25 to
0.75 mm changes the effect of a lossy dielectric collar on admittance
by **2.17%**.
The [independent surface calculation](../../assembly/feed/README.md)
gave the same change.

Use two 1 mm radius PEC rods and a balanced, uniform axial current at
285 MHz. The collar covers radii 1.05 to 1.50 mm and extends 2 mm on
each side of the gap center. Its relative permittivity is $2-j0.1$.
Hold the physical drive fixed while subtracting the bare admittance
from the loaded one. Here are the [level 3 observations](work-3.csv).

| Current radius | Bare impedance (Ω) | Loaded minus bare admittance (µS) |
| --- | ---: | ---: |
| 0.25 mm | 72.47124 + j2.68807 | 3.52336 + j26.42224 |
| 0.50 mm | 72.47112 + j2.19159 | 3.16281 + j26.47988 |
| 0.75 mm | 72.47092 + j1.90116 | 2.95128 + j26.51023 |
| Full 1 mm face | 72.47064 + j1.69510 | 2.80094 + j26.53028 |

The port voltage is the negative axial electric field integrated
through the gap and averaged across the current disk. At 0.50 mm
radius and 1 V peak the collar dissipates 1.15194 µW.
Drop the direct source term in the [meridian work equation](method.md)
and the predicted admittance change falls from 26.67 µS in magnitude to
0.0000054 µS. That term is purely reactive in this formulation. The
real power at fixed current would still appear correct.

A **voltage span** uses a different physical model. The open tube
continues through the feed, with voltage applied along both faces.
The current paired with it is the average sheet current along the span.
For the separate 500/21 mm span comparison at 299.792458 MHz the
calculated impedance was 85.0133 + j49.3572 Ω. This differed from
the [earlier open tube result](../../physics/feed/dynamic.csv) by
1.26 mΩ. Neither model includes a cable, solder joint or balun.

## A local test catches a failure that the solve residual misses

When a very thin source forces one ampere, the enclosed current
$Q=2\pi r H_\phi$ near its edge is almost exactly one ampere. Work
depends on the small difference $1-Q$. The solver checks how many
digits remain and [checks the voltage a second way](method.md#an-inexpensive-check-in-the-solver)
using a larger disk where available. This needs one more trace of the
same solution.

The [first calculations](conditioning-1.csv) predate this check. All
five use the same bare rods, with the collar region filled by air.
The reference integrates the [exact radius derivative](../../assembly/feed/method.md#differentiating-the-source-radius)
from the independent 0.25 mm source. The discrepancies concern complex
impedance.

| Source radius | Equation residual | Direct work error | Rim reconstruction error | Guarded solve |
| --- | ---: | ---: | ---: | --- |
| 100 µm | 6.3e−13 | 26.5 ppm | 26.5 ppm | Returned |
| 10 µm | 6.0e−15 | 26.4 ppm | 26.4 ppm | Returned |
| 1 µm | 1.7e−15 | 30.7 ppm | 26.4 ppm | Returned |
| 100 nm | 7.4e−16 | 0.252% | 26.3 ppm | Stopped on work disagreement |
| 10 nm | 9.3e−16 | 1.36% | 26.2 ppm | Stopped on roundoff risk |

These are stress cases for the ideal current distribution. The solver
has no fixed radius cutoff. A stop means that the chosen mesh or
precision cannot support the requested work calculation. Changing the
current radius also changes the model.

## Independent comparisons

Each entry is the largest relative discrepancy in parts per million.
The [protocol](protocol.md) defines the loads, references and criteria.
The first three radii use the independent integral equation directly.
The full-face reference uses its 0.75 mm result and the analytic
radius derivative.

| Observable | [Level 1](work-1.csv) | [Level 2](work-2.csv) | [Level 3](work-3.csv) |
| --- | ---: | ---: | ---: |
| Complex impedance including open control | 27.2 | 7.39 | 12.75 |
| Loaded minus bare admittance | 44.3 | 6.34 | 4.49 |
| Change of that difference from 0.25 to 0.75 mm | 54.1 | 10.47 | 3.75 |
| Collar heat at 0.50 mm | 42.0 | 4.72 | 1.59 |

The independent comparisons have finite accuracy too. The open-tube
discrepancy grows by 0.56 mΩ on the last refinement. For the rods,
the local checks find less than 0.25 µΩ disagreement between work
measurements and a relative gap-averaged field profile error below
$8\times10^{-10}$. These checks alone cannot measure the error from
the rest of the antenna or the absorbing boundary.

## Changing the dielectric

Keep the 0.50 mm source, frequency and mesh fixed. Change the relative
permittivity in the direction $0.6-j0.8$. At [level 2](material-2.csv)
the admittance derivative was $26.142+j18.208$ µS starting from air
and $18.560+j13.642$ µS starting from the lossy collar. The largest
discrepancy against the [earlier meridian calculation](../../physics/feed/dynamic.csv)
was 0.11 ppm, down from 37.2 ppm at [level 1](material-1.csv).

Across both levels, the derivatives of terminal current, magnetic
field at the outer collar corner and total heat agreed with finite
differences to 0.080%. The forward and reverse derivatives of the
[same scalar](protocol.md) agreed to $6.4\times10^{-8}$ relative.
The [radiation study](../flux/README.md) checks how this small load
changes the complex field away from the antenna.

## Reproduce

Run from a checkout with the package dependencies installed.
The comparison uses only the standard library and the archived data.
The guard checks that the three resolved thin sources still work and
that any returned impedance agrees with the reference to 0.1%. It
preserves the original unguarded records. The last two commands
regenerate the work and material tables.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B -S -m experiments.field.gap.compare
python -m unittest tests.axial.test_gap
python -m experiments.field.gap.guard
python -m experiments.field.gap.study 1 2 3
python -m experiments.field.gap.study --derivatives 1 2
~~~
