# A doublet with insulated ladder line

A 7.1 MHz doublet has two 10 m arms, 15 m above the soil. Its feeder
runs past a wall on the way down to the tuner. How much does the wall
change the load?

Run the [standalone example](../examples/ladder_fed_doublet.py) with
Antsolve installed and a C++17 compiler on Linux or macOS. You can copy
just this script.

```sh
python examples/ladder_fed_doublet.py
python examples/ladder_fed_doublet.py --refine
```

## Start with the wire positions

Give the two tips, the two wire axes at the feed and the displacement
from feed to arms. Here the axes are 50 mm apart along y. The first wire
runs to the negative x tip and the second to the positive x tip. All
coordinates and radii are in metres.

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

The corners are where the straight axes would meet. The wire follows
a circular arc inside each corner. Each straight arm runs 9.990 m from
its open tip to its first bend. For a diagonal run from x = 3 m at the
tuner, put both feed corners at x = 3 m and use
`line_vector=(-3, 0, 14)`. The wire spacing stays fixed along the line.
The direction from one feed corner to the other must be perpendicular
to the line.

At the bottom a voltage rises from the first wire to the second along
continuous metal. The bends here leave 40 mm of straight metal. To keep
the source width fixed while varying wire spacing, specify `drive_span`
explicitly.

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

The first shift holds the antenna fixed. The second moves the wall in
+y. The slope is local to this clearance. Change `--clearance-mm` for a
new solution. Body translations, voltage, jacket outer radius and
material permittivities can carry gradients. To change the arm lengths
or spacing here, rebuild the fixed geometry. For trainable arm lengths
on bare wires see the [wire design guide](design.md).

## Check the change you care about

| At the tuner | First mesh | Finer mesh |
| --- | ---: | ---: |
| Impedance without wall, Ω | 297.7366 − j684.8770 | 297.7052 − j684.8087 |
| Impedance with wall, Ω | 297.4995 − j684.5966 | 297.4659 − j684.5261 |
| Change from adding wall, Ω | −0.2371 + j0.2803 | −0.2392 + j0.2826 |
| Reactance slope, mΩ/mm | −3.151 | −3.222 |

Subtract the two solutions **on each mesh** before rounding. Refinement
moves the predicted wall contribution by about 3 mΩ, or 0.8% of the
finer result. The slope changes by 2.2%. Both the mesh and integration
orders changed here. The [more detailed study](insulated-doublet.md)
puts the same panel 0.5 mm closer and concentrates the wall mesh near
the wires. It also checks heating and the effect of insulation thickness.

The first mesh uses 18 panels per arm, 24 per leg, three per bend
and four on the drive. The second uses 24, 32, four and six respectively
and increases the wall divisions to 10 × 1 × 20. `arm_panels` and
`line_panels` must be even. `grading=3` concentrates
resolution near both ends of each straight run. Use `grading=1` for
uniform cuts and `lead_panels` to resolve any passive leads. Both meshes
keep `m=1`, the first angular harmonic around the wire. Check higher
orders separately for close conductors.

For a separate [power check](diagnostics.md#which-terms-enter-the-power-check),
use `from antsolve import diagnostics` and call
`diagnostics.power_balance(loaded, orders=(8, 12))` inside
`torch.no_grad()`. A small power discrepancy can coexist with an
[unresolved wall contribution](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/panel/README.md#how-a-coarse-mesh-fooled-a-power-check).

### Do the feeder currents cancel?

```python
from antsolve.solvers.joint.feeder import pair_currents

pair = pair_currents(loaded, *antenna.legs(), [8.0], direction=(0, 0, 1))
print("Common current per wire at 8 m in peak µA", 1e6 * abs(pair.common.item()))
```

The model predicts **2.17 µA** of common current per wire here at
1 V peak. The sign convention takes both metal currents upward, the
positive feed wire first. Their half sum is the common current.
`legs(body=...)` selects the conductor by its zero-based index in a
larger assembly. Use [several planes or the spatial RMS](feeder-site.md#read-the-currents-on-both-wires)
to describe the rest of the line.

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

Prepare the new geometry in place of `antenna`, or run the example
with `--wire-factor 4`. A factor of 1 leaves a panel alone. Each
factor of 4 makes four equal lengths. Choose the panels once on the
original mesh and reuse that selection as you change the factors.
This changes resolution independently of `--refine`, which also changes
the wall and integration orders.

With 1 V peak at the tuner the results are as follows. The last
column compares the complex currents on successive meshes at
25 heights, every 0.5 m from 2 to 14 m. It reports the largest
change relative to the local current on the finer mesh.

| Factor | Wire panels | Common per wire at 3 m | At 8 m | Largest change |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 100 | 0.20985 µA | 2.16701 µA | — |
| 2 | 110 | 0.21118 µA | 2.16721 µA | 1.10% |
| 4 | 130 | 0.21134 µA | 2.16722 µA | 0.14% |

The largest change is at 3 m both times. It includes phase as well
as magnitude. On the first split the feed impedance moves by just
0.00017 Ω. Even perfect agreement there would say little about a
small current beside the wall. See the [separate comparison with a
volume model](validation.md#how-much-common-current-does-the-wall-induce)
at 199.5 mm clearance.
