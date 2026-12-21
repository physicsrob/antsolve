# A finite wall beside a balanced feed line

How does a 150 mm thick dielectric wall change the input impedance of
a ladder-line-fed doublet? The wall runs parallel to the line from
1.3 to 3.7 m above the coordinate origin. Its nearest face is 200 mm
from the positive-$y$ conductor. The drive is 1 V peak in every case.

The [free-space protocol](protocol.md) and [soil extension](soil-protocol.md)
use the same physical wall and doublet. Each calculation subtracts
the bare antenna in its own environment. This isolates the effect of
adding the wall. In particular, $\Delta F$ includes the change in
wire currents and the radiation from the wall at fixed voltage.

## Free space

The [fine volume solution](wall.csv) predicts a change from
$357.793-j932.737$ Ω to $357.437-j932.286$ Ω. The wall absorbs
9.885 nW out of 179.271 µW accepted. That is about 55 parts per
million, small enough for a global power check alone to miss the
entire loss.

| Observation at 1 V peak | Volume result | Largest change on refinement |
| --- | ---: | ---: |
| Added impedance | −0.35623 + j0.45124 Ω | 0.237% |
| Slope away from the wire | 3.68083 − j5.08716 Ω/m | 0.363% |
| Field changes in $p$, $q$ | 99.66 + j168.76 µV, −19.46 + j2.40 µV | 0.154% together |
| Internal heat | 9.885 nW | 0.320% |

The [first grid study](pilot.csv) with two to four cells across the
thickness left the result unresolved. At six to eight cells all four
quantities pass their refinement checks. This last volume change is
the largest for every row. Changing the wire mesh moves each by less
than 0.04%. Power imbalance stays below $2\times10^{-13}$ of feed work.

The impedance derivative at zero contrast is $-0.27152+j0.33116$ Ω
per unit of real relative permittivity using the integrated bare field.
The [centered tests](pilot-controls.csv) check the discrete counterpart
and the translation derivative separately. The [fine receive checks](wall-controls.csv)
recover both transmitted field components to better than $10^{-11}$
relative. The four files match the [digest](free.sha256) in `53ef2e5`.

## Over soil

The [second calculation](soil.csv) places **both** the bare and loaded
doublet over the same soil. The wall changes the input impedance from
$428.204-j908.888$ Ω to $427.809-j908.490$ Ω.

| Observation at 1 V peak | Volume result | Largest change on refinement |
| --- | ---: | ---: |
| Added impedance | −0.39568 + j0.39804 Ω | 0.243% |
| Slope away from the wire | 4.35029 − j4.57519 Ω/m | 0.363% |
| Field changes in $p$, $q$ | 152.81 + j96.21 µV, −54.94 − j2.94 µV | 0.151% together |
| Internal heat | 9.576 nW | 0.326% |

The soil changes the partition of accepted work. The downward flux
includes an evanescent contribution in addition to propagating waves.

| Power in µW | Bare wire | With wall |
| --- | ---: | ---: |
| Accepted | 212.10064 | 212.12784 |
| Sky | 170.44379 | 170.45295 |
| Soil, propagating | 37.33806 | 37.34660 |
| Soil, evanescent | 4.31878 | 4.31872 |
| Wall | 0 | 0.00958 |

All ten refinement checks pass. The change in volume resolution
again dominates each primary observation. The additional checks vary
interpolation of the reflected field in the wall, the wire projection
and the Sommerfeld table separately. None moves a primary observation
by more than 0.00006%. The [power quadrature check](soil-power.csv)
changes the sky and ground terms by less than 0.000001%. The absolute
imbalance stays below $3\times10^{-9}$ of accepted work for both
systems. The [receive check](soil-controls.csv) includes the reflected
plane wave. These records match the [digest](soil.sha256) in `1308aa8`.

### Does the wall unbalance the feed line?

At 8 m height in the soil case, integrate the axial current around
each conductor, taking **upward** as positive on both sides. Call the
positive-$y$ leg current $I_+$ and the other $I_-$. Their half-sum
$C=(I_++I_-)/2$ measures common current. The half-difference
$D=(I_+-I_-)/2$ measures differential current.

The bare doublet cancels $C$ to about $10^{-15}$ A. With the wall,
$C=-0.4795+j2.0910$ µA, a magnitude of 2.145 µA, or 0.153% of
$|D|$. This [follow-up measurement](soil-currents.csv) used only the
fine soil mesh after the primary comparison was fixed. It has its
own [digest](soil-currents.sha256) in `0b5500a`. It has no separate
current refinement study. One cut cannot measure the peak common
current or assign radiation to the feed line.

## What this checks

The [volume calculation](method.md) solves for the mean electric field
inside every material cell. A second calculation of the received
current tests both complex far-field components. Heat follows from
the material loss throughout the wall. Compare it locally with the
work done by the antenna field, less the wall's own outgoing power,
and globally with the difference between accepted and outgoing power.

The [wire equation](../../assembly/wirecheck/system.py) retains the
earlier smooth cylindrical metal model. In the soil case, reflected
interactions come from a [spatial Sommerfeld calculation](../reference/method.md),
including the wall's reflection back onto itself. The wall volume and
its coupling use no installed solver code. Common assumptions about
the feed, wire and local material properties remain. These are
numerical tests for separated, homogeneous bodies with ideal metal.

## Read the records

In the CSV files, `air_` means the wire without the wall in the same
environment. `dZ`, `dP` and `dQ` are loaded minus bare, in Ω and V.
`dy_Z` is per metre **away from the wire**. The field components
use the global phase origin. Pairs ending in `_re` and `_im` are
complex quantities. Power columns are in watts. Imbalance is the
signed excess of outgoing power plus heat over accepted work as a
fraction of that work.

The fine grid has 64 × 8 × 128 cubic cells and 196,608 internal
field components. Change each of these separately when checking the
last refinement.

| Control | Fine | Alternative |
| --- | --- | --- |
| Cells through the wall | 8 | 6 |
| Near-cell quadrature | 8 | 7 |
| Wire panels | 196 | 98 |
| Wire angular order | 2 | 1 |
| Wire self quadrature | 10 | 8 |
| Field samples per tile | 12 × 6 × 10 | 10 × 5 × 8 |
| Wire-to-wall quadrature, axial × ring | 8 × 8 | 7 × 7 |

The wire-to-wall control also changes the maximum ratio of integration
interval to clearance from 1.5 to 1.8. The cell quadrature control
changes the more distant pair rules together with the near rule.
The replay checks all eight bare free-space records against the
[previous doublet](../../assembly/wirecheck/doublet.csv), restoring
the original 1 V scale from its one-watt fields.

## Reproduction

Use the Python standard library for replay. For regeneration use
NumPy and SciPy plus a C++17 compiler with OpenMP for the wire.
Start in the repository root with a fresh output directory.
The optional cache stores wire matrices keyed by geometry and source.

~~~sh
(cd experiments/field/slab && sha256sum -c free.sha256 soil.sha256 soil-currents.sha256)
python -m experiments.field.slab.check
python -m experiments.field.slab.soil_check
python -m experiments.field.slab.currents
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest discover -s experiments/field/slab -t .
python -m experiments.field.slab.study "$out" --cache "$out/wire" --pilot
python -m experiments.field.slab.check "$out/pilot.csv" --pilot
python -m experiments.field.slab.study "$out" --cache "$out/wire"
python -m experiments.field.slab.check "$out/wall.csv"
python -m experiments.field.slab.soil_study "$out" --cache "$out/wire"
python -m experiments.field.slab.soil_check --folder "$out"
python -m experiments.field.slab.currents --measure --folder "$out" --cache "$out/wire"
python -m experiments.field.slab.currents --folder "$out"
~~~
