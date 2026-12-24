# A ladder line, a wall and the ground under them

The two sides of a balanced line can be close together yet see very
different surroundings. Put the line beside a wall. One wire is now
nearer the dielectric. Both wires drive fields inside the wall, and
those fields act back on the wires.

To build the entire installation in one script, start with the
[ladder-fed doublet](ladder-fed-doublet.md). The examples below use
an explicit path for more control of the individual cuts.

Start with a [7.1 MHz doublet](assemblies.md#a-ladder-line-beside-a-support).
Its two 10 m arms are 15 m high. Two 2 mm wires, 50 mm apart on centre,
run 14 m down to the feed. The turns are smooth and the drive is 1 V
peak over 40 mm of continuous metal. The entire antenna, including both
sides of the feeder, participates in the solution.

These examples use [Antsolve's Python surface solver](assemblies.md). It
needs a C++17 compiler on Linux or macOS. The scripts share the geometry
in [feeder_clearance.py](../examples/feeder_clearance.py). Keep that file
in the same directory if you copy the examples. The wires here are bare.
For the same installation with continuous insulation see the
[jacketed doublet](insulated-doublet.md).

## Place a wall beside the line

[feeder_wall.py](../examples/feeder_wall.py) places a 1.2 m wide,
150 mm thick and 2.4 m high panel beside the lower end of the feeder.
Its front face is 200 mm from the nearer wire surface. This first
comparison isolates the effect of the wall in free space.

![Top view of the two wires and wall, and front view of the triangles concentrated opposite the feeder.](figures/feeder-wall.svg)

Run the snippet from the `examples` directory after installing the package.

```python
from feeder_wall import antenna

system = antenna(divisions=(8, 1, 16))
bare = system.without_solid().solve()
loaded = system.solve(epsilon_r=4 - 0.2j)
print("Impedance change in ohms", (loaded.impedance - bare.impedance).item())
print("Heat in the wall in watts", loaded.absorbed_power().item())
```

The three numbers specify the mesh divisions along x, y and z.
The example starts with a `box` centred at (0, 0.301, 2.5) m with
full dimensions (1.2, 0.15, 2.4) m. Its `panel` function puts more of
the x divisions directly in front of the feeder, where the field
varies most rapidly. `epsilon_r` is the
complex relative permittivity of the whole panel. Negative imaginary
part gives loss. This model represents a uniform finite wall with
air on all sides. It omits studs, cavities, reinforcement and a
connection to earth.

Move the panel along +y with `shifts=((0, 0, 0), (0, dy, 0))` on the
solve. A tensor `dy` in metres lets PyTorch estimate the effect of
moving the wall. Use `python feeder_wall.py --refine` to check how
sensitive the answer is to the wall and wire meshes. Test the *change*
in impedance or field between bare and loaded configurations at each
resolution. Total power can balance with an inadequate wall mesh.

In free space, adding this wall changes the impedance by
**−0.357 + j0.452 Ω**. Moving it away reduces the magnitude of
that change by about **6.28 mΩ per mm** at this position. A second
calculation that fills the wall with 65,536 volume cells agrees
within 0.32% on all four comparisons, including the heat in the wall.

Try filling the box with air by setting `epsilon_r=1`. A physically
invisible wall should leave the impedance unchanged. Our first coarse
mesh passed the total power check but this air test produced **0.052 Ω**
of spurious change. On the example mesh it fell to **0.0023 Ω**.
The [wall study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/panel/README.md) checks this
error against the size of the actual wall effect.

Use `python feeder_wall.py --soil` to include ground under both the line
and the wall. This uses the half-space described below and retains it
when the wall is removed. The bottom of the wall is 1.3 m above ground.
The impedance change becomes **−0.397 + j0.399 Ω**.

Does the wall unbalance the line? Halfway up the feeder at 8 m, the
common-mode current rises from essentially zero to **2.15 µA** at 1 V,
about **0.153%** of the differential current. The
[independent calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/panel_ground/README.md#does-the-wall-unbalance-the-line)
puts it at 2.15 µA too. That comparison is for this one height.
The current varies along the feeder.

## Read the currents on both wires

Try unbalancing the doublet itself in free space. Give one arm a
9 m reach and the other 11 m. Keep the feed centered. From the
`examples` directory, run

```python
import numpy as np
from feeder_clearance import doublet
from antsolve import DefaultSolver
from antsolve.solvers.joint.feeder import pair_currents, pair_current_rms, fit_current_waves

drive = doublet(exchange=1.0)
tx = DefaultSolver().solve_surfaces(drive, frequency_hz=7.1e6, order=8)
right, left = (0, 18), (0, 8)
up = (0, 0, 1)
z = np.linspace(2, 14, 61)
pair = pair_currents(tx, right, left, z, direction=up)
rms = pair_current_rms(tx, right, left, (1.005, 14.990), direction=up)
print("Common current at 8 m in peak amperes", pair.common[30].item())
print("RMS ratio along the straight line", (rms.common / rms.differential).item())

wave = fit_current_waves(z, pair.differential, beta=tx.k, plane_m=15)
print("Reflection referred to the arm axes", wave.reflection.item())
print("Relative fit residual and condition", wave.relative_residual.item(), wave.condition)
```

Each pair of indices selects a body and a `TubePath` section, counting
lines and arcs from zero. Here both legs belong to one tube. Sections
18 and 8 identify the long vertical runs, including any adjacent
straight sections up to the turns. Both currents point up for the
measurement, even though the path goes down and back up. A different
`direction` measures positions from the world origin along that axis.
With [`ladder_fed_doublet`](ladder-fed-doublet.md#do-the-feeder-currents-cancel)
use `plus, minus = antenna.legs()` in place of the section numbers.

The common current per wire is half the sum of the signed currents.
The differential current is half the first minus half the second.
The ring integrals count only metal current, including on a jacketed
wire. The net metal current through a loop around both wires is
`2 * pair.common`. Compare complex currents before taking magnitudes.
Two equal meter readings can hide a phase imbalance.

A ratio at one height can grow near a differential current null.
The spatial RMS integrates squared magnitudes across the whole chosen
interval, splitting at the cuts on **either** leg. It retains the
peak phasor convention. Set `exchange=0` for the balanced control.
Swapping the two arm lengths reverses the
[common current](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/bends/sensitivity.md#what-a-symmetric-objective-cannot-see).

| Arm reaches | Common current per wire at 8 m, magnitude | Common / differential spatial RMS | Differential fit residual |
|---|---:|---:|---:|
| 10 m and 10 m | below 1 pA | below $10^{-12}$ | 0.00445% |
| 9 m and 11 m | 413 µA | 23.7% | 0.00415% |

The differential wave fits almost equally well in both cases.
It misses the large change in balance. The table describes the
solved currents on this idealized bare doublet at 1 V peak.

The reflection estimate assumes a single differential wave traveling
up the line and its reflection. The example uses the free-space phase
constant for the bare pair in air. For another line supply a justified
`beta` in rad/m and optional `attenuation` in Np/m. Inspect the relative
residual and change the sample window. Half-wavelength sampling can
make it impossible to separate the waves. A good fit alone cannot
locate the physical terminal plane or identify the cause of imbalance.
See the [field and receiver checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/transitions/README.md).

## Follow the power into the ground

[feeder_soil.py](../examples/feeder_soil.py) puts a floating metal
support alongside the feeder. The support ends 2 m above the soil.
Both conductors can radiate and the ground can take up energy.

```python
from feeder_soil import antenna

model = antenna()
tx = model.solve()
split = tx.power_split(order=10)
print("Watts into the sky", split.radiated.item())
print("Watts into the ground", split.ground.item())
print("Power imbalance in watts", (split.total - tx.accepted_power).item())
```

`ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005)` selects a
uniform half-space below z=0. `PerfectGround()` selects an ideal
reflecting plane. Both types come from `antsolve.design`. With no
`ground` argument the entire space is air. Keep every body strictly
above the plane when using ground. An elevated support is electrically
isolated. A grounded mast, ground rods and buried wires would require
a different model.

The solver resolves each contribution to the ground power separately.

* `ground_propagating` measures energy transmitted by waves that can
  travel through air to great distances.
* `ground_evanescent` measures energy transferred by fields that decay
  away from the conductors in air. These fields can deliver power to
  the ground without appearing in a far-field pattern in air.

The split refers to the waves **in air**. Both contributions can reach
the lower medium even if it is lossless. In that case power entering
the lower region continues to propagate there.

For the [example assembly](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/soil/README.md) with a
50 mm gap and perfect metal, about **804 mW** per accepted watt go
into the sky and **196 mW** enter the soil. The evanescent component
accounts for **20 mW** of that second figure. Raising both conductors
by 1.25 m reduces this component to **18 mW**. The division of power
depends on the antenna and soil.

Run `python feeder_soil.py --lift-m 1.25 --sensitivity` to raise both
the antenna and the support by 1.25 m and differentiate the feed
resistance. `--gap-mm` moves just the support. `--copper` includes an
approximation for resistive loss in both conductors.
Use `--refine` to put more cuts along the doublet and its feeder while
keeping the mast unchanged. The [study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/soil/README.md)
also varies the number of cuts and angular orders on the mast.

### Add a dielectric cover above a half-space

Use `LayeredGround` in `DefaultSolver().solve_surfaces` or
`DefaultSolver().prepare_surfaces`. Each `GroundLayer` is a flat, laterally
infinite slab. List the slabs from the outer face at z=0 down to the
`Soil` substrate. The same reflection calculation applies to excitation,
coupling, near fields and radiation.

In this [dipole and liquid example](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/liquid/README.md),
the tube axis is 10 mm from the liquid. A nominal 2 mm wall occupies the
last part of that distance. Put the tube axis **8 mm above z=0**.

```python
from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import GroundLayer, LayeredGround, round_dipole

tank = LayeredGround(
    layers=(GroundLayer(thickness_m=0.002, epsilon_r=3.7),),
    substrate=Soil(epsilon_r=37.9, conductivity_s_per_m=1.85),
)
port = round_dipole(
    (-0.02575, 0, 0.008), (0.02575, 0, 0.008),
    radius=0.0018, span=0.002, m=0, arm=12, parts=2,
)
tx = DefaultSolver().solve_surfaces(port, frequency_hz=2450e6, ground=tank)
print(tx.impedance.item(), tx.power_split(order=12).ground.item())
```

This example keeps only the azimuthally uniform current for comparison
with an [independent tube calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/research/validation/liquid/tank.py).
It omits the tank edges, feed hardware and any tuning parts. Refine the
wire and its angular order separately from `ground_order`.

* Give fixed real permittivities of at least 1 and nonnegative
  conductivities in S/m. A layer defaults to zero conductivity.
  A zero thickness omits the layer. The materials are isotropic and
  nonmagnetic. Keep relative permittivity nondecreasing with depth to
  exclude high-index films that could guide waves.
* The fields and all detached bodies stay above z=0. The reported
  `ground` power crosses that plane and includes both loss in the
  cover and power entering the substrate. The calculation does not
  separate individual layers' absorption.
* Changing the thickness moves the substrate. To keep the same axis
  distance to the liquid in a wall-free control, set the height to
  10 mm and use `ground=tank.substrate`. Use fixed layer data when
  differentiating a placement or drive.

## Check energy and resolution

For a driven assembly, compare `accepted_power` against

```python
outgoing = tx.power_split(order=10).total
loss = tx.dissipated_power()
print("Power discrepancy", ((outgoing + loss) / tx.accepted_power - 1).item())
```

`radiated_power()` and `power_split().radiated` include only the
upper hemisphere over ground. In free space both cover the whole
sphere. `near_field` includes the reflected fields of the solved
currents. `inward_flux` measures power entering a cube above the
interface. On reception the flux also includes the incident wave and
its reflection. The scattered fields by themselves exclude this
illumination. In particular, `power_split()` in reception measures
scattered power. The shorted ports accept zero power.

Refine the wire and wall separately from the ground integration.
`ground_order` sets the reflected interaction at preparation, including
the field returned to each body by its own image. `order` in
`power_split` controls the separate radiation and transmission
integrals. Use integers from 6 to 24 for both, starting at 10. Increasing
the power order alone leaves the solved antenna unchanged. Very close
clearances and electrically large spans can exceed the quadrature
budget. The solver reports this condition explicitly.

Electrically small panels deserve a separate check. At fixed geometry,
increase the surface integration `order` and compare the material
response. In a [low-frequency control](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/low/README.md)
at 71 kHz, order 8 even gave the wrong sign for the material slope.
Antsolve now [corrects the static magnetic interaction](assemblies.md#check-the-dielectric-response).
At 7.1 MHz the dominant error for this wall came from the triangle layout.

See the [independent comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/README.md) for
the test geometries, wire and material resolutions and limits on
interpreting a small shift.

## What happens right at a wire?

On a smooth, perfectly conducting surface away from the source, the
electric field along the metal must vanish. In a calculation, the
surface charge can jump at an artificial boundary between two mesh
panels. A field sample taken ever closer to that boundary can grow
even as a finer mesh improves the solution overall.

The [local field study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/field/local/README.md) integrates
over whole panels on the two-wire feeder in free space. Refining
630 mm panels to 420 mm reduced the combined tangential field by
33–34% on all four original spans. It also found a case where
two samples along a panel missed the field near the end of the mast.
These tests help locate the error. They do not yet choose a mesh for you.
