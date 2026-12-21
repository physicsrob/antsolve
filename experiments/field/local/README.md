# A local field check on modeled ladder line

**Shortening the wire panels from 630 to 420 mm reduces the local
tangential field by 33–34% on all four original spans.** Right at
a panel boundary the axial field can still grow without bound.
Measure the field over complete panels and check for angular modes
the model cannot represent.

A smooth perfect conductor requires zero tangential field away from
the drive. This study uses the [7.1 MHz doublet](../../../examples/feeder_clearance.py)
with 1 mm radius wires, 50 mm center spacing, a 1 V peak drive and a
floating support at 50 mm surface clearance. The [loaded cases](../../assembly/site.py)
are fixed. Only the exterior field evaluation and its integration
change here.

## How the residual changes with the mesh

The integrated surface RMS values are in mV/m. Each column gives
the three axial levels in order, with panel lengths 1,260 / 630 /
420 mm. Both legs retain the mean and angular orders 1 and 2. The
support mesh stays fixed. Combined RMS includes both components.

| Height (m) | Leg | Axial | Hoop | Combined |
| --- | --- | ---: | ---: | ---: |
| 13.04–14.30 | +y | 6.09 / 4.62 / 3.89 | 104.88 / 52.24 / 34.78 | 105.05 / 52.45 / 34.99 |
| 13.04–14.30 | −y | 6.09 / 4.66 / 3.91 | 105.94 / 52.78 / 35.08 | 106.11 / 52.99 / 35.30 |
| 8.00–9.26 | +y | 5.77 / 3.75 / 2.94 | 70.25 / 35.16 / 23.20 | 70.49 / 35.36 / 23.38 |
| 8.00–9.26 | −y | 5.89 / 3.71 / 2.94 | 70.73 / 35.30 / 23.44 | 70.97 / 35.49 / 23.62 |

The axial component alone falls by 15.8–21.7% on the last step.
On the finest mesh, **86–97% of axial mean square lies within one
wire radius of a panel boundary**. The earlier [60-station study](../../assembly/route/local/)
could not resolve this contribution reliably. Using the same
stations at the analytic surface limit shows a sampling bias of
up to 0.70% in axial RMS. The exterior extrapolation contributed
up to another 0.14%.

The [new calculation](integrate.py) integrates the logarithmic
core analytically. A direct, independently graded rule agrees
within 0.000017% in axial RMS. The largest change from doubling
angular samples from six to twelve was 0.033% in combined RMS.
These checks concern integration of each **fixed discrete current**.
The mesh changes in the table concern the current itself.

## The spike at 13.880 m

The basis keeps axial current continuous at a join and allows the
discrete surface charge to jump. That jump produces an axial field proportional to
$\log(8a/r)$, where $a$ is wire radius and $r$ is distance from the
join. Its square has a finite surface integral. The hoop field stays
finite with a steep slope. The join is a numerical boundary within
a smooth conductor.

On the finest mesh of the positive leg, the solved current predicts
a logarithmic coefficient of **38.761 mV/m RMS** around the wire.
Moving ten times closer changes the leading term by about 89.25 mV/m.
The [ordinary exterior calculation](evidence/seam.csv) approaches that
rate directly above the join.

| Distance above the metal | Axial RMS | Hoop RMS |
| ---: | ---: | ---: |
| 1 µm | 270.52 mV/m | 0.64 mV/m |
| 0.1 µm | 359.87 mV/m | 0.98 mV/m |
| 0.01 µm | 449.13 mV/m | 1.02 mV/m |

These are six-angle samples. The complex slope measured over the
last decade agrees with the predicted coefficient within 0.016%.
The largest complex difference between the ordinary exterior
integral and the [modal calculation](trace.py) is
$6.0\times10^{-8}$ V/m across the finite-height probes.

Five millimeters down the leg, at 13.875 m, the surface limit exists.
The previous quadratic extrapolation from 10, 5 and 2.5 µm gives
RMS errors of $4.9\times10^{-11}$ V/m axial and $1.7\times10^{-7}$
V/m hoop. The earlier [probe reversal](../../assembly/route/local/)
comes from a change in panel position. Refinement put this probe
205 mm above a panel midpoint where it had been 110 mm below one.

## Which local check is useful?

A jump in surface charge is cheap to calculate. On a long, straight
panel it estimates both the strength of the narrow axial peak and
the slope of the broader hoop field. It cannot see a current mode
that the model never allowed.

The following comparisons hold the physical geometry fixed. The angular
order $M$ retains the mean and both phases of each harmonic through $M$.
Values are combined RMS in mV/m on the positive leg. The estimate in the
last column adds the measured **missing angular orders** at two Gauss
rings per panel to the prediction from solved currents, in mean square.

| Axial level | $M$ | Height (m) | Integrated | Charge only | With two rings |
| ---: | ---: | --- | ---: | ---: | ---: |
| 1 | 0 | 13.04–14.30 | 358.39 | 1.88 | 359.02 |
| 1 | 0 | 8.00–9.26 | 1,488.55 | 1.17 | 1,488.43 |
| 2 | 1 | 13.04–14.30 | 52.95 | 52.78 | 53.29 |
| 2 | 1 | 8.00–9.26 | 46.77 | 35.35 | 46.78 |

All collinear panels on the observed leg contribute only through $M$
to the two tangential components. At each ring, evaluate just the
remaining panels at twelve angles and remove the represented modes.
This tests the missing angular content without integrating a singular
field on the observed leg. Two rings cost 24 ordinary observations
per panel. The charge-only part uses no observations.

This is information the feed impedance can obscure. At level 1,
raising angular order from 0 to 2 changes impedance by just
0.099 Ω. On the lower of the original spans the tangential RMS
drops from 1,489 to 70.5 mV/m. At order 2 the estimate with
two rings differs from the integrated result by at most 1.23%
on the original spans and 2.11% on individual panels there.
The missing-mode RMS changed by less than $3\times10^{-16}$ V/m
when we included the straight leg in the field evaluation as a check.

### Test at the lower end of the support

After selecting that estimate we checked a separate span of the same
installation. The support ends at 2 m, inside the **1.70–2.96 m** span
of the positive leg. We kept the estimator unchanged.

| Axial level | Integrated (mV/m) | With two rings (mV/m) | Difference |
| ---: | ---: | ---: | ---: |
| 1 | 25.08 | 23.21 | −7.45% |
| 2 | 11.69 | 11.73 | +0.34% |
| 3 | 8.61 | 7.89 | −8.34% |

The level 2 agreement hides panel errors of +10.13% and −8.90%.
On level 3 one panel is underestimated by 16.50%. The two dense
integration rules agree on the combined result to within 0.00001%
here. The discrepancy belongs to the estimator.

[An alternative](sampling.py) observes the **full** tangential field
on a few rings, correcting for the portion of the squared static ring
profile missed by the sparse rule. With two rings the raw axial
estimate can be 89% low on the original spans. The analytic correction
reduces the largest axial error there to 2.95%, with combined RMS
within 1.08%. At the lower support tip this corrected combined
estimate can still err by 5.90%.

**Recommended use.** Check the omitted orders to decide whether more
angular modes merit a trial. Compare corrected full-field estimates
using two and four rings per panel. That change was at most 0.45%
on the original spans and 5.01–7.53% near the lower support tip.
Where the samples disagree, evaluate the full integral before
choosing a finer mesh. Increasing the sample count alone did not
improve accuracy monotonically. These ranges describe this experiment
and provide no universal acceptance threshold.

## Reproduce

From the checkout root, replay the [recorded values](evidence/) with
only the Python standard library.

    python -S -m experiments.field.local.assess

The [derivation](method.md) gives the exact limit, the two independent
spatial rules, and the assumptions behind the predictions. With the
numerical dependencies and a C++17 compiler installed, check the
prescribed currents and repeat the calculation in a new directory.

    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
    python -m unittest experiments.field.local.test_trace experiments.field.local.test_integrate
    python -m experiments.field.local.study /tmp/field-local
    python -S -m experiments.field.local.assess /tmp/field-local

This is a research diagnostic for the specified open, perfectly conducting
round tubes in free space. The installed solver and the current space
remain unchanged. No estimate here bounds the error in a port quantity,
radiated power, pattern or another installation.
