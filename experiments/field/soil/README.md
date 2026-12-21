# One watt above soil

Feed a doublet through two bare parallel wires. With the support in
place, the model sends **804 mW into the sky** and **196 mW into the
soil** per accepted watt. Of that second amount, **20 mW** comes from
fields that decay with distance in air. Integrating the far field in
air alone cannot reveal how much energy these fields carry into the soil.

The [Python example](../../../examples/feeder_soil.py) uses a continuous
conductor with rounded bends and a 40 mm voltage span at the bottom of
the line. The 10 m arms are 15 m high, the feed is 1 m high and the
wire radius is 1 mm. A 12 m floating metal tube, 10 mm in radius, is
parallel to one leg. It has 50 mm surface clearance and ends 2 m above
the plane. Frequency is 7.1 MHz. The upper medium is air. The lower
half-space has relative permittivity 13 and conductivity 5 mS/m.
All metal in these comparisons is perfectly conducting.

## What changes when we raise the antenna?

Move the feeder, both arms and the mast up 1.25 m. Leave the observation
phase origin and the interface where they were. Normalize each solution
by its own accepted power for the last three columns.

| Setting, with mast | Accepted at 1 V peak | Input impedance | Upward | Propagating downward | Evanescent downward |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Free space](free_fine.csv) | 179.53 µW | 357.85 − j931.99 Ω | 500.0 mW | 500.0 mW | 0 |
| [Soil, feed at 1 m](nominal_fine.csv) | 212.42 µW | 428.26 − j908.09 Ω | 803.6 mW | 176.0 mW | 20.4 mW |
| [Soil, feed at 2.25 m](lifted_fine.csv) | 203.00 µW | 428.84 − j934.01 Ω | 799.9 mW | 182.2 mW | 17.9 mW |

The downward classification is made in air. The free-space control
uses the lower hemisphere. In the soil tests, deleting just the
evanescent term gives a 2.04% and 1.79% power deficit respectively,
even though the antenna is well above the interface.

At the lower height, raising all conductors changes the impedance at
**+4.12 − j20.67 Ω/m**. At the higher placement the resistance slope
has reversed. The local derivative there is **−3.18 − j20.37 Ω/m**.
Use a fresh solution after a substantial move.

## Can the method resolve the mast?

The bare and supported input impedances are both about 1,000 Ω in
magnitude. The relevant shift is less than 1 Ω. We subtract at each
resolution and check the complex difference independently of the two
totals. Moving just the mast in +y gives the local gap derivative.

| Environment | Change adding the mast | Slope as the gap increases |
| --- | ---: | ---: |
| Free space | +0.0562 + j0.7523 Ω | −2.81 − j39.10 Ω/m |
| Soil | +0.0519 + j0.7970 Ω | −2.57 − j41.39 Ω/m |
| Soil, raised | +0.0686 + j0.7937 Ω | −3.43 − j41.22 Ω/m |

The [first mesh](nominal_example.csv) missed the refined total impedance
by only 0.027% but the small change by 3.00%, the gap derivative by
4.61% and the difference between the two transmitted patterns at 1 V
by 4.11% in the specified direction. The example now uses the refined
mesh. Earlier work includes a [free-space clearance search](../../assembly/README.md#below-50-mm).
The 50 mm tests here provide no new crossing prediction over soil.

## How the checks work

[earth.py](../earth.py) integrates the reaction of the ground on
both conductors, including each conductor's own reflection. Restricting
the matrix to the driven antenna gives the bare case. A reciprocal
reaction with the bare currents independently checks the difference in
impedance. With 1 V peak, the first variation is
$dZ = Z^2 J^{T} (dA) J$. The transpose has no conjugation. Both
vertical phases contribute to the derivative for a common lift.
Motion of the mast relative to the wire changes the direct interaction
as well as the reflected one. The first run also exercised the public
solve and both complex PyTorch derivatives separately.

The [protocol](../reference/protocol.md) specifies the direction,
polarizations, fixed voltage and fixed power measurements and the
limits on each difference. The [spatial comparison](../reference/method.md)
integrates the reflected field in space and uses a separate current
expansion on the mast. The free-space control must recover the earlier
[impedances and fields](../../assembly/predictions/site-pec-fine.csv).
The older field columns were normalized to one accepted watt.

All **62 comparisons** passed. The largest differences across the
six configurations were 0.0032% in impedance, 0.055% in the mast's
impedance effect, 0.0040% in the common height derivative and 0.141%
in the gap derivative. The largest change in a field difference was
0.083% at fixed voltage and 0.027% at fixed accepted power. Every
individual power component agreed within 0.0025%. The biggest
resolution effect in either calculation was 0.166%, for the gap
derivative when changing the angular order on the mast.

The primary mesh has 2,586 current coefficients. Use axial level 2 and
angular order 2 on the doublet, 40 panels and order 2 on the support.
The integration orders are 10 for self interactions, 7 for coupling,
10 for the ground spectrum and 10 for power. We also test these choices
one at a time.

| Record suffix | Change from the primary calculation |
| --- | --- |
| `wire_finer` | Refine cuts along the entire doublet to level 3 |
| `wire_angular` | Remove angular order 2 on the doublet |
| `support_finer` | Use 64 panels on the mast |
| `support_modes` | Include angular order 3 on the mast |
| `quadrature` | Use self and mutual orders 8 and 6 |
| `projection` | Increase the order of the current transforms by 4 |
| `spectrum` | Use ground order 14 |
| `power` | Integrate the outgoing power at order 14 using the same currents |

## Reproduce

In a checkout with the runtime dependencies and C++17, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cache=$(mktemp -d)
python -m experiments.field.earth example --controls --cache "$cache"
python -m experiments.field.earth fine --vary-power --cache "$cache" --where free nominal lifted
python -m experiments.field.earth wire_angular quadrature support_finer --cache "$cache" --where free nominal lifted
python -m experiments.field.earth wire_finer support_modes --cache "$cache" --where free nominal lifted
python -m experiments.field.earth projection spectrum --cache "$cache" --where nominal lifted
python -S -m experiments.field.check_earth
```

The optional cache saves direct interaction matrices under a key
including the geometry, materials, rule and kernel source. Use
`--out another_directory` on the numerical commands to keep the
original tables intact.
