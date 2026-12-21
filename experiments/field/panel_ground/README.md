# A dielectric wall beside a feeder above soil

Put the [same wall and doublet](../panel/README.md) above soil with
relative permittivity 13 and conductivity 0.005 S/m. The panel starts
1.3 m above the soil and 200 mm from the nearer wire. The wall ends at
3.7 m. There is no mast in this comparison.

At 7.1 MHz the impedance of the bare antenna is **428.332 − j909.101 Ω**.
Keeping the ground under both models, adding the wall changes the
impedance by **−0.397 + j0.399 Ω**. Moving the wall away reduces the
magnitude of this change by **6.32 mΩ per mm** at this position.

## How well can we resolve the change?

The [surface calculation](center8.csv) represents the wall with currents
on its six faces. It uses 2,507 unknowns including the metal. The
[independent calculation](../slab/README.md) fills the wall with 65,536
cells and computes its interaction with the ground by a different method.
Both include reflection from the ground back onto the wall itself.
The calculations share the idealized feed and cylindrical wire model.

| Quantity at 1 V peak | Difference | Largest surface change | Largest volume change | Limit on difference |
| --- | ---: | ---: | ---: | ---: |
| Complex impedance change | 0.261% | 0.111% | 0.243% | 1% |
| Derivative for wall motion | 0.087% | 0.235% | 0.363% | 3% |
| Complex far-field change | 0.211% | 0.117% | 0.151% | 2% |
| Heat in the wall | 0.316% | 0.219% | 0.326% | 1% |

The [protocol](../slab/soil-protocol.md) also requires changes on each
side to stay below half the last column. The surface controls vary
[x](center10.csv), [y](center_y.csv), [z](center_z.csv), [wire length
per panel](center_level.csv), [angular order](center_m.csv) and
[integration order](center_q.csv). Two further checks raise the order
from 10 to 14 for the [reflected field](center8_spectrum.csv) and
[outgoing power](center8_power.csv) separately. In the files `air_`
means the same wire above the same soil with the wall removed.

Replacing the wall material with air gives a fictitious impedance
change of 0.00225 Ω, about 0.40% of the actual signal. The
[coarse mesh](first.csv) gives 11.57% even though the power balances.
It also checks the clearance derivative against the public PyTorch solve.

## Where the power goes

The feed supplies 212.087 µW. Of that, 170.420 µW radiates into the sky,
37.339 µW enters the soil as propagating waves and 4.318 µW enters it
through evanescent fields. The wall absorbs another **9.545 nW**,
equivalent to 45.0 µW per watt accepted. We count wall heating separately
from soil absorption. See the [mast study](../soil/README.md) for the
effect of raising a different assembly.

## Does the wall unbalance the line?

At 8 m height, orient both leg currents upwards. The common component
is their half-sum and the differential component is their half-difference.
With the wall absent, symmetry cancels the common current to within
2 × 10⁻¹⁵ A in both calculations. The wall breaks this symmetry.

| Calculation | Common current magnitude | Differential magnitude | Ratio |
| --- | ---: | ---: | ---: |
| [Surface](center8.csv) | 2.1495 µA | 1.40643 mA | 0.15283% |
| [Volume](../slab/soil-currents.csv) | 2.1453 µA | 1.40632 mA | 0.15254% |

This follow-up uses one height and one fine volume mesh. The complex
common currents differ by 0.198%. Changing the surface discretization
moves that phasor by at most 0.115% across the controls above. The
measurement falls outside the four original comparisons. It tells us
neither the peak current along the line nor the behavior of a wall
touching the ground.

## Reproduce

Use the [volume commands](../slab/README.md#reproduction) for the
independent calculation. Run these surface commands from the checkout.
Use `--out` with a fresh directory on each numerical command to leave
the published records intact. The final command replays the stored
free-space and soil comparisons with the Python standard library.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cache=$(mktemp -d)
python -m experiments.field.panel_soil first --controls --cache "$cache"
python -m experiments.field.panel_soil center8 center10 center_y center_z --vary-power --cache "$cache"
python -m experiments.field.panel_soil center_q center_level center_m --cache "$cache"
python -m experiments.field.panel_soil center8 --spectrum --cache "$cache"
python -S -m experiments.field.check_panel
~~~
