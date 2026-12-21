# How much does an isolated support matter above soil?

A 12 m metal tube stands 50 mm from the feed line of a 7.1 MHz doublet.
The arms are 15 m above lossy soil and the drive is 1 m above it.
We measure the change in complex impedance and outgoing field when the
support is added, then raise both objects by 1.25 m and repeat the test.
The [protocol](protocol.md) fixes the geometry, the sign of the slopes,
the drive and the error scales.

The [independent calculation](method.md) integrates the reflected field
in physical space, using a Sommerfeld table and an analytic image. The
support uses a global expansion with the expected open-rim behavior.
The antenna self interaction and current basis are shared with the
[earlier wire study](../../assembly/wirecheck/README.md). Agreement
here cannot rule out a defect shared by both doublet models.

## What changes

At the original height, introducing soil changes the bare feed
impedance by **70.409 + j23.848 Ω**. Adding the tube above soil shifts
that result by another **0.05182 + j0.79745 Ω**, just 0.0795% in
magnitude relative to the bare impedance. The small support signal
gets its own convergence test.

| Placement | Bare impedance (Ω) | Supported impedance (Ω) | Change on adding support (Ω) |
| --- | ---: | ---: | ---: |
| Free space | 357.779 − j932.709 | 357.835 − j931.957 | 0.05614 + j0.75271 |
| Soil | 428.188 − j908.862 | 428.240 − j908.064 | 0.05182 + j0.79745 |
| Soil, 1.25 m higher | 428.759 − j934.779 | 428.828 − j933.985 | 0.06852 + j0.79409 |

Move the assembly up or the support out, with all drive parameters
held fixed. Each entry is a complex impedance derivative in Ω/m.

| Placement | Height, bare | Height, supported | Support clearance |
| --- | ---: | ---: | ---: |
| Free space | 0 | 0 | −2.809 − j39.159 |
| Soil | 4.102 − j20.666 | 4.116 − j20.666 | −2.574 − j41.446 |
| Soil, 1.25 m higher | −3.195 − j20.366 | −3.183 − j20.371 | −3.429 − j41.283 |

In the chosen oblique direction at the original height the support
changes the outgoing field coefficient by 67.91 µV at a fixed 1 V drive
and 3.519 mV at one accepted watt. Each value is
$\|F_{\rm with}-F_{\rm bare}\|_2$ across the two complex polarizations.
The CSV files retain both components at each drive.

## Where the power goes

Power in µW at 1 V peak, integrated from the solved currents. Over
soil the lower propagating and evanescent parts both enter the ground.
Together they carry 19.64% of accepted power at the original placement.

| Placement | Support | Accepted | Sky | Propagating | Evanescent |
| --- | --- | ---: | ---: | ---: | ---: |
| Soil | Absent | 212.106 | 170.448 | 37.339 | 4.319 |
| Soil | Present | 212.427 | 170.706 | 37.396 | 4.325 |
| Soil, 1.25 m higher | Absent | 202.695 | 162.136 | 36.922 | 3.638 |
| Soil, 1.25 m higher | Present | 203.001 | 162.380 | 36.978 | 3.643 |

## Resolution and scope

Across 76 measurements the largest imbalance is below 0.000002% of
accepted power. Omitting evanescent transmission leaves a 2.04% deficit
at the original height and 1.79% after the lift. The free-space runs
also reproduce the [archived support results](../../assembly/wirecheck/support.csv)
for impedance, slope and the one-watt field.

All 62 reference quantities met their [resolution budgets](protocol.md#decisions).
The largest change came from adding the third angular harmonic on the
support. It moved the gap slope by 0.1651% and the support impedance
change by at most 0.081%. The support field change moved by less than
0.110% at 1 V and 0.045% at 1 W. Separate changes of the reflected
operator, power quadrature and source projection each moved all measured
quantities by less than 0.00002%.

These are changes under refinement of the reference. The study covers
one frequency, soil and feed model. The support is detached from earth
and from the doublet. No conclusion about contact, close approach to
the interface, burial or a general bound on error follows from it.

## Check or reproduce

From the repository root, use just Python to replay the comparisons from
the [nominal measurements](nominal.csv) and the [held-out
measurements](lifted.csv).

~~~sh
python -m unittest experiments.field.reference.test_check experiments.field.reference.test_records
python -m experiments.field.reference.check
python -m experiments.field.reference.check --lifted
~~~

To regenerate the data, use NumPy, SciPy and a C++17 compiler with OpenMP.
The cache reuses free-space blocks across placements. For a staged run,
pass `--part` with `free` (nominal only), `core`, `projection_axial`,
`projection_angular`, `earth_spectrum` or `earth_table`. Finish each
placement with `--part join` after all of its stages complete.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.field.reference.test_projection experiments.field.reference.test_reflection \
  experiments.field.reference.test_matrix experiments.field.reference.test_radiation
python -m experiments.field.reference.study "$out" --cache "$out/blocks"
python -m experiments.field.reference.study "$out" --cache "$out/blocks" --lifted
python -m experiments.field.reference.check --directory "$out"
python -m experiments.field.reference.check --directory "$out" --lifted
~~~
