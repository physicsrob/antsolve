# Which matters more, the insulation or the wall?

Suppose you have a 7.1 MHz doublet fed with ladder line. The wire you
can buy has 0.55 mm of insulation instead of 0.50 mm. You can also
move a nearby wall panel 10 mm farther away. Which change will you see
at the tuner?

For this installation, the extra plastic adds **14.6 Ω** of reactance.
Moving the panel takes away **0.030 Ω**. Even removing the panel
altogether takes away only **0.285 Ω**. These are predictions at the
foot of the feeder. The tuner itself is outside the model.

![The copper surface and insulation run around all four bends. The line has 50 mm centres, with 199.5 mm of air between the jacket and wall.](figures/insulated-doublet.svg)

## Make the comparison

From the `examples` directory after [installation](../README.md#install-and-run-the-optimizer),
run `python insulated_doublet.py`. The [example](../examples/insulated_doublet.py)
uses the antenna in [feeder_clearance.py](../examples/feeder_clearance.py)
and the panel in [feeder_wall.py](../examples/feeder_wall.py).
Keep all three files together. This surface calculation needs a C++17
compiler on Linux or macOS. Use `--refine` for a second wire and wall mesh.

Give `solve` the **outside radius**, measured from the metal axis.
`Jacket` belongs to the tube. `epsilon_r` on the solve describes the
separate panel. Each position in `shifts` is a displacement in metres
from the original geometry. Here is the calculation with the two
adjustable dimensions exposed in millimetres.

```python
import torch
from insulated_doublet import installation
from antsolve.solvers.joint import Jacket

model = installation()
thickness = torch.tensor(0.50, dtype=torch.float64, requires_grad=True)
motion = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
cover = Jacket(outer_radius=0.001 + thickness / 1000, epsilon_r=2.3 - 0.01j)
with torch.no_grad():
    base = model.without_solid().solve(jacket=cover)
loaded = model.solve(
    jacket=cover,
    epsilon_r=4 - 0.2j,
    shifts=((0, 0, 0), (0, motion / 1000, 0)),
)
stock, wall = torch.autograd.grad(loaded.impedance.imag, (thickness, motion))
print("Wall contribution in ohms", (loaded.impedance - base.impedance).item())
print("Estimated changes in reactance", 0.05 * stock.item(), 10 * wall.item())
```

The two solutions keep the insulation, copper and soil in place.
`base` removes just the panel. On the example mesh the result goes
from 297.75 − j684.92 Ω to 297.51 − j684.63 Ω. The changes we care
about are small compared with either impedance.

### What did PyTorch differentiate?

Increasing thickness keeps the metal axes fixed. It adds plastic
everywhere and slightly reduces the air space to the panel. Increasing
motion moves only the panel. Both derivatives come from one backward
pass through the solution at the original dimensions.

| Change from the same starting point | Local slope | First prediction | Separate solve |
| --- | ---: | ---: | ---: |
| Insulation 0.50 → 0.55 mm | +299.6 Ω/mm | +14.98 Ω | +14.60 Ω |
| Panel 10 mm farther away | −0.00326 Ω/mm | −0.0326 Ω | −0.0304 Ω |

The final column changes one dimension at a time and solves again.
The slopes describe the start of the move. A longer move follows
a curve. The [paired checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/site/README.md)
repeat both changes on a finer mesh.

## Why does so little plastic matter?

The strongest electric field on a long straight wire is often in the
first fraction of a millimetre outside the metal. Adding insulation
puts polarizable material there, over the full length of both arms
and both legs of the line. The two wires store more electric energy
at a given voltage. The wave on the line slows down.

In [two separate lengths of this line in free space](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md),
the plastic lowers the predicted differential line impedance from
469 to 455 Ω and the wave speed by about 3%. The impedance looking
into the complete antenna also depends on the lengths, bends, load
at the top of the line and surrounding fields. That is why the
reading at the tuner can be so different from 455 Ω.

The panel is 1.3 m above the soil and closer to one leg. Its field
changes both currents, including the little current that flows in the
same direction on both wires. A single ideal transmission line with
an assigned characteristic impedance cannot tell us that current.

We can also ask whether the [bare-wire wall calculation](feeder-site.md)
will still predict the wall's effect after we insulate the copper.
On the finer mesh, compare the impedances with and without the wall
for each wire stock, leaving everything else in place.

| Copper doublet | Change from adding the wall | Magnitude |
| --- | ---: | ---: |
| Bare | −0.390 + j0.383 Ω | 0.546 Ω |
| 0.50 mm insulation | −0.241 + j0.285 Ω | 0.373 Ω |

The wall effect shrinks by **32%**. Simply adding the bare-wire
correction to the insulated antenna would miss much of the change
we set out to predict.

## Where does the power go?

The source imposes a total of 1 V peak along 40 mm of continuous metal.
Current can flow through the driven span under the plastic. The
model uses a copper surface with conductivity 58 MS/m and homogeneous
soil with relative permittivity 13 and conductivity 5 mS/m.

```python
with torch.no_grad():
    flow = loaded.power_split(order=10)
    wall_heat = loaded.absorbed_power(order=10)
    accounted = flow.total + loaded.dissipated_power(order=10)
    print("Feed and accounted power in watts", loaded.accepted_power.item(), accounted.item())
    print("Sky and soil", flow.radiated.item(), flow.ground.item())
    print("Copper and insulation", loaded.conductor_losses.item(), loaded.jacket_losses.item())
    print("Wall", wall_heat.item())
```

`flow.ground` includes energy carried into soil by fields that die away
in air. `dissipated_power()` sums losses in metal, insulation and
separate solids. `absorbed_power()` counts just the separate solids.

Here is the [finer copper calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/site/copper.csv)
with the panel in place. The last column scales the source to deliver
one watt to the antenna.

| Destination | At 1 V peak | Per watt accepted |
| --- | ---: | ---: |
| Sky | 207.68 µW | 778 mW |
| Soil | 50.76 µW | 190 mW |
| Copper | 7.92 µW | 29.7 mW |
| Insulation | 0.642 µW | 2.40 mW |
| Wall | 11.52 nW | 43.1 µW |

Which comparison answers the question “Does the wall get warmer?”
At 1 V the insulated antenna accepts **267 µW** and the bare one
accepts **219 µW**. The wall takes about 20% more power with the
insulation. Deliver the same power to each antenna and the wall
takes about 1.5% less with insulation.

[Power balance](feeder-site.md#check-energy-and-resolution) can expose
a missing loss channel. By itself it says little about a shift of
a few tenths of an ohm.

## When to trust the approximation

The [current along both wires](validation.md#how-much-common-current-does-the-wall-induce)
has a separate numerical check. A second model changes the conductor,
insulation, wall and ground calculation together. The two methods
agree more closely on the 25-height profile than at some individual
heights near the top of the wall. [Refining the wire locally](ladder-fed-doublet.md#refine-the-wire-beside-the-wall)
helps distinguish a mesh effect from a change in the installation.

Antsolve solves for polarization inside the jacket and charge on both
cylindrical faces and any annular ends. The wall and ground see
the leading moments of the polarization current combined with the
current on the metal. Feed current and copper loss use only the metal
current. [The derivation and tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/README.md)
show where this approximation enters.

* Here a uniform jacket touches the metal all the way to both open
  ends. On a [closed loop](assemblies.md#close-a-loop-of-round-wire)
  the insulation continues through the first ring without end faces.
  [Routed sleeves](insulation.md#insulation-on-a-routed-tube) can
  leave sections bare or enclose an air layer, on open or closed wires.
  A straight dipole can also have a [physical feed gap](insulation.md).
  On a bent wire the applied voltage is an idealization. The model
  omits the connector, winding, balun and supporting hardware.
* Use passive, homogeneous, nonmagnetic insulation. With the
  $e^{j\omega t}$ convention, $\Re(\epsilon_r)\ge1$ and
  $\Im(\epsilon_r)\le0$. For full coverage touching the metal,
  use $b/a\ge1.0001$ with metal radius $a$ and outer radius $b$.
  The [electrical radius](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/periodic/README.md)
  $k_0 b\sqrt{|\epsilon_r|}$ can reach **0.09** for this type of
  covering when $b/a\le6$ and $|\epsilon_r|\le3$. Otherwise use
  **0.05** or less. A small error in total impedance can still matter
  for the coating alone. On a [uniformly excited circular loop](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/periodic/README.md#uniform-drive-on-a-circle)
  of radius $2b$ the total impedance differs from a full field solution
  by 0.022%, the coating shift by 14.4%.
  Omit `jacket` for bare wire. For several conductors supply one
  jacket or `None` per metal in [body order](assemblies.md#keep-the-physical-and-numerical-choices-separate).
* Leave clear air outside the plastic, including at bends and above
  ground. Refine angular as well as axial resolution. Closely spaced
  jackets can require [more harmonics than the model retains](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/close/README.md).
  In a [direct field check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/projection/README.md)
  the projection changed the electric field by less than one part per
  million at nine points on this wall and by nearly 6% close to one
  dipole tip. The check holds the solved currents fixed.
  The solver supports driven ports here. Plane-wave reception,
  fields inside the insulation and a metal surface residual beneath it
  are unavailable.
* Outer radius, material properties of the jacket and wall, body
  translations and voltages can carry PyTorch gradients. The path,
  metal radius, conductivity, soil, frequency and mesh are fixed for
  each derivative.

The [wall comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/volume/README.md) uses a
second method for the panel and shares the jacket model. The
[straight dipoles](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/axial/README.md) check the
jacket separately. Neither test measures this antenna. The
[bench protocol](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/bench/README.md) specifies how
to isolate the effect of the stock, the wall and their interaction.
