# A conducting rod on a plate or box

Use `bonded_rod` when current must turn from a metal plate onto a vertical
rod. The rod is a thin-walled polygonal tube. Each lower rim edge belongs
to one roof triangle and one tube triangle. They carry the same current
through that edge, with opposite signs for outward flux. Current can vary
around the rim. No metal spans the hole and there is no contact impedance.

## The two drive positions

This [surface calculation](assemblies.md) needs Linux or macOS and
a C++17 compiler. Run the two Python blocks in order.

This example puts a 60 mm rod on a 100 mm cube standing on an infinite
perfect conductor. A 1 V peak source drives a 7.5 mm band of continuous
metal. Moving it up by 22.5 mm leaves the joint passive.

```python
from antsolve import DefaultSolver
from antsolve.solvers.joint import bonded_rod

base = bonded_rod(0.100, 0.100, length=0.060, radius=0.0008, span=0.0075,
                  height=0.100, grounded=True, rings=3)
raised = base.with_drive(start=0.0225, span=0.0075)
box = DefaultSolver().prepare_surfaces((base, raised), frequency_hz=1140e6, order=8)
low, high = box.solve_drives(((1, 0), (0, 1)))
print("Base admittance, mS", 1000 * low.current[0].item())
print("Raised admittance, mS", 1000 * high.current[1].item())
print("Current entering the passive rim, mA",
      1000 * raised.rim_current(high.currents[0]).item())
print("Accepted and radiated, W", high.accepted_power.item(),
      high.radiated_power().item())
```

On this coarse mesh the base admittance is **42.668 + j11.974 mS**.
The raised drive gives 27.948 + j7.317 mS at its terminals and
34.732 + j8.012 mA through the rim. Terminal current is the average
axial current in the driven band. The difference between the currents
at two cuts accounts for charge accumulating on the intervening metal.

The [independent calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/physics/bond/README.md)
found 42.59 + j11.45 mS at the base with a finer tube and box. The
[digitized measurement](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/evidence/box.csv)
reads about 44.5 + j0 mS. The experiment used a 780 mm square sheet.
[The box experiment](antenna-validation.md#8-monopole-on-a-conducting-box) compares
the finite-sheet model with both measured rod positions. Agreement
between solvers and power balance can coexist with a substantial
discrepancy from the experiment.

## Choose the return conductor

All dimensions are fixed in metres. The plate has width along x and
depth along y. Its center lies on the z axis. The tube extends along
+z from `(*offset, height)`. Radius is measured to the polygon vertices.
Use `cap=True` for a flat conducting tip.

| Geometry | Arguments |
| --- | --- |
| Plate at z=0 | Leave height at zero |
| Roof with four walls and an open bottom | Set a positive height |
| Box on a finite sheet | Set height and screen, giving a side length or (width, depth) |
| Box on an infinite PEC plane | Set height and grounded=True with an open rod tip |

For a finite sheet the bottom wall edges join the sheet at the opening
beneath the box. The sheet is centered on the box, with `screen_cells`
intervals per margin. Radiation includes both hemispheres. To model
the 780 mm sheet and the second mounting 51.5 mm toward one corner, use

```python
offset = (0.0515 / 2**0.5,) * 2
corner = bonded_rod(0.100, 0.100, 0.060, 0.0008, 0.0075,
                    height=0.100, offset=offset, screen=0.780, rings=12)
tx = DefaultSolver().solve_surfaces(corner, frequency_hz=1180e6, order=8)
print("Offset admittance, mS", 1000 * tx.current.item())
print("Radiated power, W", tx.radiated_power(order=24).item())
```

This gives 20.216 + j2.273 mS at the base. The
[comparison across sixteen readings](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/bond/README.md)
shows the effect of mesh refinement and compares both mounting positions
with the earlier wire and patch model.

With `grounded=True`, the box walls continue into their PEC image at
z=0. The mesh and solved coefficients include that image. Pass the
ports together on their own to Antsolve, without a separate `ground`
argument. The solver excites both copies, measures terminal current
above the plane and integrates radiation over the upper hemisphere.
Only fixed horizontal translations are supported in this case.

## Check the mesh

- Increase `rings` around the contact. The [passive rim study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/bond/README.md)
  found a 2.08% current change from three to six rings in a related setup.
- Refine `axial` along the rod and `around` in multiples of eight.
  More sides also change the polygon. An explicit sequence of increasing
  cuts from 0 to length lets several drives share a fixed mesh. Include
  every drive edge. Use `with_drive` on the original port for each region.
- Vary the even count `divisions` per plate edge, `vertical` on the walls,
  and `screen_cells` on an optional finite sheet independently. The graded
  roof rings must fit between the rod and the first grid cuts.

This model omits the connector, feed cable, contact resistance and sheet
thickness.
