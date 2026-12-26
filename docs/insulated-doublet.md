# A doublet with insulated ladder line

A 7.1 MHz doublet has two 10 m arms, 15 m above the soil. The feeder
passes a wall on its way down to the tuner. Which will change the load
more, buying wire with 0.05 mm more insulation or moving the wall 10 mm?

In the [wire stock comparison](#make-the-comparison), the extra plastic
adds **14.6 Ω** of reactance at the foot of the line. Moving the wall
away takes off **0.030 Ω**. These predictions depend on the route of
the whole feeder.

| Calculation | Air gap to the wall | Start here |
| --- | --- | --- |
| Build the antenna and refine the mesh | 200 mm from the jacket | [Standalone example](#start-with-the-wire-positions) |
| Compare two wire stocks at the same wall position | 200 mm from the copper, initially 199.5 mm from the jacket | [Compare insulation and wall position](#make-the-comparison) |

Both calculations use the [surface solver](assemblies.md) with a 1 V
peak drive, 58 MS/m copper and homogeneous soil. Install Antsolve on
Linux or macOS with a C++17 compiler. For the first calculation, run
the first four Python blocks in order or run these commands from
the root of the source archive or checkout.

```sh
python examples/ladder_fed_doublet.py
python examples/ladder_fed_doublet.py --refine
```

## Start with the wire positions

Give the two tips, the two feed corners and the displacement from
feed to arms in metres. The wire axes are 50 mm apart along y.

```python
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import Jacket, box, ladder_fed_doublet

a, b = -0.025, 0.025
antenna = ladder_fed_doublet(
    (-10, a, 15), (10, b, 15),
    feed=((0, a, 1), (0, b, 1)), line_vector=(0, 0, 14),
    radius=0.001, arm_bend_radius=0.010, feed_bend_radius=0.005,
)
```

The wire follows an arc inside each corner. Each straight arm is
9.990 m long. For a diagonal feeder, set both feed x coordinates to
3 m and use `line_vector=(-3, 0, 14)`. The line must be perpendicular
to the direction between the feed corners.

At the bottom the source imposes a voltage rise from the first wire
to the second along continuous metal. The two bends leave a 40 mm
straight span. Give `drive_span` explicitly to keep the driven length
fixed when changing the spacing.

| Center spacing | `drive_span` | Driven length | Undriven lead at each end |
| --- | --- | ---: | ---: |
| 50 mm | omitted | 40 mm | 0 mm |
| 50 mm | 0.020 m | 20 mm | 10 mm |
| 80 mm | 0.020 m | 20 mm | 25 mm |

The source represents the terminal voltage at the foot of the line.
This model omits the tuner, balun, connectors and spacers. To route
more turns, draw the [individual lines and arcs](assemblies.md#describe-a-bend).

## Add the insulation, soil and wall

The copper radius is 1 mm and the plastic is 0.5 mm thick. The
nearest wall face sits 200 mm from the **outside of the plastic**.
The panel measures 1.2 m by 2.4 m with a thickness of 150 mm.
Its lower edge is 1.3 m above ground.

```python
import torch

cover = Jacket(outer_radius=0.0015, epsilon_r=2.3 - 0.01j)
front = b + cover.outer_radius + 0.200
wall = box((0, front + 0.075, 2.5), (1.2, 0.15, 2.4), divisions=(8, 1, 16))
site = DefaultSolver().prepare_surfaces(
    antenna, frequency_hz=7.1e6, conductivity=58e6, solid=wall,
    ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005), order=8,
)
base = site.without_solid().solve(jacket=cover)
motion_mm = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
loaded = site.solve(
    jacket=cover, epsilon_r=4 - 0.2j,
    shifts=((0, 0, 0), (0, motion_mm / 1000, 0)),
)
(slope,) = torch.autograd.grad(loaded.impedance.imag, motion_mm)
print("Wall effect in ohms", (loaded.impedance - base.impedance).item())
print("Reactance slope in milliohms per mm", 1000 * slope.item())
```

The first shift holds the antenna fixed. The second moves the wall
along +y. Use `--clearance-mm` with the [script](../examples/ladder_fed_doublet.py)
to try another gap. Rebuild the geometry to change the arms or spacing.
For trainable bare wire lengths see [Python designs](design.md).

## Check the change you care about

| At the tuner | First mesh | Finer mesh |
| --- | ---: | ---: |
| Impedance without wall, Ω | 297.7366 − j684.8770 | 297.7052 − j684.8087 |
| Impedance with wall, Ω | 297.4995 − j684.5966 | 297.4659 − j684.5261 |
| Change from adding wall, Ω | −0.2371 + j0.2803 | −0.2392 + j0.2826 |
| Reactance slope, mΩ/mm | −3.151 | −3.222 |

Subtract the two solutions **on each mesh** before rounding. Refinement
moves the wall contribution by about 3 mΩ (0.8%) and its slope by 2.2%.
The first mesh uses 18 panels per arm, 24 per leg, three per bend and
four on the drive. The finer mesh uses 24, 32, four and six respectively,
10 × 1 × 20 divisions on the wall, and higher integration orders.

`arm_panels` and `line_panels` must be even. Use `grading=3` to concentrate
cuts at both ends of straight runs, `grading=1` for uniform cuts and
`lead_panels` for passive leads. Both meshes retain the first angular
harmonic (`m=1`). Check higher orders separately for close conductors.

### Do the feeder currents cancel?

```python
from antsolve.solvers.joint.feeder import pair_currents

pair = pair_currents(loaded, *antenna.legs(), [8.0], direction=(0, 0, 1))
print("Common current per wire at 8 m in peak µA", 1e6 * abs(pair.common.item()))
```

At 1 V peak the common current per wire at 8 m is **2.17 µA**.
Measure both wires upward, positive feed wire first. Half their
complex sum gives the common current. `legs(body=...)` selects a
conductor by zero-based index. For balance along the entire line use
[several planes or the spatial RMS](feeder-site.md#read-the-currents-on-both-wires).

### Refine the wire beside the wall

The wall extends from 1.3 to 3.7 m above ground. Split the wire panels
whose centers lie from 1.3 to 4.2 m, including half a metre above
the wall. Keep the bends, drive, wall and soil unchanged.

```python
import numpy as np
from antsolve.solvers.joint import subdivide_tube

tube = antenna.surface
z = tube.frame(np.arange(tube.panels), 0.5)[0][:, 2]
near = (1.3 <= z) & (z <= 4.2)
local = subdivide_tube(antenna, np.where(near, 4, 1))
```

Prepare `local` in place of `antenna` or run the script with
`--wire-factor 4`. A factor of 1 keeps the original panel. This check
holds the rest of the mesh and the integration orders fixed. The last
column gives the largest change in complex current relative to the
finer result over 25 heights from 2 to 14 m in 0.5 m steps.

| Factor | Wire panels | Common per wire at 3 m | At 8 m | Largest change |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 100 | 0.20985 µA | 2.16701 µA | — |
| 2 | 110 | 0.21118 µA | 2.16721 µA | 1.10% |
| 4 | 130 | 0.21134 µA | 2.16722 µA | 0.14% |

At 3 m the first refinement changes the current by 1.10%, yet the feed
impedance moves by only 0.00017 Ω. Refine against the quantity you
want to predict.

## Make the comparison

For this second calculation keep the **metal axes and the wall fixed**
as the jacket grows. The wall starts 0.5 mm closer to the wire than in
the first example. The wire cuts also change and the wall mesh
concentrates cells near the feeder. Compare changes within each setup.

![The copper surface and insulation run around all four bends. The line has 50 mm centres, with 199.5 mm of air between the jacket and wall.](figures/insulated-doublet.svg)

Start a fresh Python session in `examples/` in the source archive or
checkout. The next two blocks reuse the names `base` and `loaded`.
Alternatively, run `python insulated_doublet.py` there, adding `--refine`
for the finer mesh. The [script](../examples/insulated_doublet.py) imports the wire path
from [feeder_clearance.py](../examples/feeder_clearance.py) and the
panel from [feeder_wall.py](../examples/feeder_wall.py).

`Jacket` takes the outside radius in metres. The permittivity supplied
to `model.solve` describes the wall. Both variables below use millimetres
so one backward pass gives the two slopes in Ω/mm.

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

Removing only the panel changes the impedance from 297.51 − j684.63 Ω
to 297.75 − j684.92 Ω. The script prints the first predictions.
To reproduce the last column, import `with_wall` from `insulated_doublet`.
Run `with_wall(model, 0.55, 0)` for thicker insulation and
`with_wall(model, 0.50, 10)` for a more distant wall. For each result
`trial`, evaluate `(trial.impedance - loaded.impedance).imag`.

| Change from the same starting point | Local slope | First prediction | Separate solve |
| --- | ---: | ---: | ---: |
| Insulation 0.50 → 0.55 mm | +299.6 Ω/mm | +14.98 Ω | +14.60 Ω |
| Panel 10 mm farther away | −0.00326 Ω/mm | −0.0326 Ω | −0.0304 Ω |

The slopes apply at the starting dimensions. The
[paired checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/site/README.md) repeat both changes on a finer mesh.

## Why does so little plastic matter?

The strongest electric field is close to the metal. The jacket fills
that region along both arms and the full length of both legs.

In [two separate lengths of this line in free space](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/line/README.md),
the plastic lowers the predicted differential line impedance from
469 to 455 Ω and the wave speed by about 3%. The impedance looking
into the complete antenna also depends on the lengths, bends, load
at the top of the line and surrounding fields. That is why the
reading at the tuner can be so different from 455 Ω.

Adding the panel also changes the balance between legs. On the finer
mesh compare each wire stock against its own result without the wall.

| Copper doublet | Change from adding the wall | Magnitude |
| --- | ---: | ---: |
| Bare | −0.390 + j0.383 Ω | 0.546 Ω |
| 0.50 mm insulation | −0.241 + j0.285 Ω | 0.373 Ω |

The effect falls by **32%**. Adding the [bare-wire result](feeder-site.md)
to the jacketed calculation would overstate the change.

## Where does the power go?

Continue with the 199.5 mm example. The plastic covers the full 40 mm
of driven metal.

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

## When to trust the approximation

Check both [power balance](diagnostics.md#which-terms-enter-the-power-check)
and the difference you are predicting. A coarse panel can pass the power
check and still give the [wrong wall response](feeder-site.md#place-a-wall-beside-the-line).
The [independent current calculation](validation.md#how-much-common-current-does-the-wall-induce)
compares all 25 heights at 199.5 mm. The two models agree better overall
than at individual heights near the top of the panel.

Antsolve solves for polarization inside the jacket and charge on both
cylindrical faces and any annular ends. The wall and soil see
the leading moments of the polarization current combined with the
current on the metal. Feed current and copper loss use only the metal
current. [The derivation and tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/README.md)
show where this approximation enters.

Use `PerfectGround()` to model a perfectly conducting plane with a clear
air gap under the jacket. It includes opposite-sign image charges in the
reactive jacket correction. Even extremely conductive soil does not
substitute for `PerfectGround()` for a jacketed wire. Soil and layered
ground reflect the combined current and omit the separate charge correction.

If the smallest air gap between jacket and ground is much smaller than
the insulation thickness, check predicted reactance and loss against a
model that resolves the jacket and ground together. Mesh refinement and
power balance cannot rule out this model error. In both examples the
lowest feed axis is 1 m above soil. The initial air gap from jacket to
wall is 200 mm in the standalone example and 199.5 mm in the wire stock
comparison.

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

A [separate volume calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/volume/README.md) checks the wall
while sharing the jacket model. [Straight dipoles](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/axial/README.md)
check the jacket separately. We have no measurement of the complete
installation. The [bench protocol](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/sleeve/bench/README.md) describes how
to isolate the effects of stock, wall and their interaction.
