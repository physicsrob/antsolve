# A 200 mm gap between wall and ladder line

The [example](../../../examples/feeder_wall.py) predicts an impedance
change of **−0.357 + j0.452 Ω** from adding the wall in free space.
An independent solver that fills the wall with 65,536 volume cells
gives **−0.356 + j0.451 Ω**. The magnitude of the change is about
0.58 Ω against nearly 1,000 Ω of feed impedance.

![Wall geometry and surface mesh. The smaller triangles are immediately in front of the feeder.](../../../docs/figures/feeder-wall.svg)

Both calculations use a [specified 7.1 MHz doublet](../slab/protocol.md).
The two wire centres are 50 mm apart. The wall has relative permittivity
$4-j0.2$, extends from 1.3 to 3.7 m along the vertical line, and has
finite edges on every side. The doublet has no metal support. See the
[second comparison](../panel_ground/README.md) for the same setup above soil.

## Subtract the same antenna

Compute both bare and loaded solutions with a 1 V peak drive. Keep
the conductor mesh unchanged within each pair. The bare solutions
of the two methods differ by about 0.25 Ω because they use different
wire resolutions. Subtracting the bare impedance from the *other*
solver would turn this into a large part of the apparent wall effect.

The [surface calculation](../panel.py) finds electric and magnetic
currents on the wall, together with the metal current. The
[volume calculation](../slab/method.md) solves for the electric
field inside the wall. Each one includes the field of the wall
acting back on the feeder. The independent volume study uses its own
dielectric and coupling calculations and the earlier wire reference.

| Quantity at 1 V | [Surface](center8.csv) | [Volume](../slab/wall.csv) | Difference |
| --- | ---: | ---: | ---: |
| Impedance change, Ω | −0.35715 + j0.45241 | −0.35623 + j0.45124 | 0.259% |
| Derivative along +y, Ω/m | 3.6845 − j5.0917 | 3.6808 − j5.0872 | 0.093% |
| Field change along p, µV | 99.834 + j169.136 | 99.657 + j168.763 | |
| Field change along q, µV | −19.525 + j2.382 | −19.455 + j2.401 | 0.213% combined |
| Heat, nW | 9.854 | 9.885 | 0.315% |

The field is the outgoing coefficient $r e^{jkr} E$ along
$(2,-1,2)/3$. Compare the two complex polarizations as one vector.
At this placement, increasing the clearance reduces the magnitude of
the impedance change at about **6.28 mΩ per mm**. This is a local
derivative. Wall heating works out to **55 µW per accepted watt**.

## How a coarse mesh fooled a power check

On our [first mesh](first.csv) the total outgoing power plus wall
heating agreed with the input to better than one part in a billion.
The wall response was nevertheless wrong by 16.6% and its motion
slope by 33.6%. Replacing the dielectric with air still moved
impedance by 0.052 Ω.

We used an [analytic two-line control](../wall/README.md) to study
where the field varies most rapidly. For the same number of triangles,
we concentrated the cuts opposite the wires. At nominal placement, let
$d=201$ mm be the distance from the nearer wire centre to the front
face. Map evenly spaced coordinates $-1\le t\le 1$ to
$x=d\sinh[t\,\mathrm{asinh}(600/d)]$ mm. The two end coordinates
stay fixed. Translate the entire mesh rigidly when differentiating.

| Grid in x, y, z | Impedance discrepancy | Slope discrepancy | Heat discrepancy |
| --- | ---: | ---: | ---: |
| [Uniform 4, 1, 8](first.csv) | 16.61% | 33.58% | 7.55% |
| [Uniform 6, 1, 12](medium.csv) | 3.48% | 10.11% | 2.12% |
| [Uniform 8, 1, 16](long.csv) | 0.85% | 2.98% | 1.17% |
| [Concentrated 6, 1, 12](center.csv) | 0.081% | 0.60% | 0.82% |
| [Concentrated 8, 1, 16](center8.csv) | 0.259% | 0.093% | 0.315% |

The comparisons use the fine volume result. Closeness on just one
observable can be accidental. The smaller concentrated grid is closer
on impedance, but its heat still changes by 0.506% on the next mesh.
The transparent control is also insufficient on its own. On the uniform
8, 1, 16 grid, replacing the material with air gives a smaller fictitious
response than on the concentrated grid while missing the heat target.

## Independent checks

The primary calculation uses 2,507 unknowns. Vary the number of cuts
in [x](center10.csv), [y](center_y.csv) and [z](center_z.csv) separately.
Change [wire panel lengths](center_level.csv), [wire angular order](center_m.csv)
and [self and mutual integration orders](center_q.csv) independently
of the wall mesh. The largest changes in impedance difference,
slope, field difference and heating were 0.116%, 0.234%, 0.113% and
0.214%. The corresponding maxima from the volume controls were
0.237%, 0.363%, 0.154% and 0.320%. Each is below half its
[comparison limit](../slab/protocol.md#primary-comparisons).

At unit permittivity the material derivative from the surface solve
differs by 0.370% from the direct integral of the bare field over
the volume. The complex bilinear product contains no conjugation.
The [pilot controls](first_controls.csv) compare both automatic
derivatives against centred perturbations and both transmitted
polarizations against receive solves. The original coarse results and
the [higher order pilot](order.csv) remain in the record.

## Reproduce

Use the [volume commands](../slab/README.md#reproduction) for the independent
solver. Run the surface commands from the checkout. For a fresh output
directory add `--out` with a directory path to each numerical command.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cache=$(mktemp -d)
python -m experiments.field.panel first --controls --cache "$cache"
python -m experiments.field.panel order medium long --cache "$cache"
python -m experiments.field.panel center center8 center_y center10 --cache "$cache"
python -m experiments.field.panel center_z center_q center_level center_m --cache "$cache"
python -S -c 'from experiments.field.check_panel import check; check()'
```
