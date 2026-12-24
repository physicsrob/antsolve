# Nearby conductors and materials

Two 2 mm copper wires run side by side with just 0.2 mm of air between
them. Drive them in phase and they radiate **99.9%** of the power they
accept. Reverse one drive and **95.2% goes into heating the wires**.
The geometry, frequency and drive magnitudes are identical.

Those are predictions for the short pair below. The opposing currents
largely cancel in the far field and crowd toward the gap. To capture
both effects, Antsolve solves for the currents **around** each conductor
as well as along it.

Use this part of the Python backend when cross sections, current
crowding or nearby materials matter. It runs on the CPU in double
precision. The first use compiles the packaged C++17 kernels on Linux
or macOS. Set `CXX` to the compiler executable if needed. For ordinary
wire designs and networks, start with the [wire guide](design.md).
To place a wall beside the feeder or account for power entering the soil,
see [the site examples](feeder-site.md).

## Two feeds on close wires

Use open circular conductors 40 mm long at 1.8 GHz. Each voltage acts
over 4 mm of continuous metal at the middle. The two ports point in
the same direction. Attach a variable to the second wire's displacement
in millimetres, keeping the meshes fixed.

```python
import torch
from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole

feeds = tuple(
    round_dipole((x, 0, -0.020), (x, 0, 0.020), radius=0.001,
                 span=0.004, arm=16, parts=4, m=9)
    for x in (0, 0.0022)
)
pair = DefaultSolver().prepare_surfaces(
    feeds, frequency_hz=1.8e9, conductivity=(58e6, 58e6), mutual_order=7
)
mm = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
equal, opposite = pair.solve_drives(
    ((1, 1), (1, -1)), shifts=((0, 0, 0), (mm / 1000, 0, 0))
)
heat = opposite.conductor_losses.sum()
(slope,) = torch.autograd.grad(heat, mm)
print("Opposite drive, µW and µW/mm", heat.item() * 1e6, slope.item() * 1e6)
```

| Peak voltages | Accepted | Radiated | Heat in both conductors |
| --- | ---: | ---: | ---: |
| 1 V, 1 V | 163.537 µW | 163.332 µW | 0.205 µW |
| 1 V, −1 V | 21.919 µW | 1.043 µW | 20.877 µW |

At the second operating point the slope is **−142.5 µW/mm**.
It describes a small change in spacing at fixed voltage. The slope
changes rapidly with distance. Recalculate it after a move.

`solve_drives` accepts one row of complex voltages per excitation
and uses a single factorization. Each answer includes the currents
and heat for that drive. For circuit calculations, `pair.admittance_matrix()`
returns the full complex matrix in siemens, with `I = Y @ V`. That call
solves the unit excitations. A zero entry in `V` shorts that port.
`impedance` is defined for a single driven port.

The [cylinder comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#close-wires)
checks both current and sensitivity against a separate perfect-metal
calculation. The [copper checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/loss/README.md)
test the material approximation and its sensitivity to angular resolution.
Open ends, bends and real feed connections add uncertainties beyond those tests.

## A ladder line beside a support

For two straight parallel feeder legs, [`ladder_fed_doublet`](ladder-fed-doublet.md)
builds the wire from its dimensions, including the bends at the arms
and feed. It uses the same surface port as the explicit path below.

The [feeder example](../examples/feeder_clearance.py) follows one wire
from a tip of a 7.1 MHz doublet, around the bends at the bottom of the
line, and up to the other tip. Each leg contributes its own field. The
support is a floating, open tube running parallel to one leg for 12 m.
Its induced currents are free to change with the gap.

Run `python examples/feeder_clearance.py --refine` from the source tree
with Antsolve installed. Try `--pec` for perfect conductors. The measured
gap is the shortest distance **between the two metal surfaces**. At
50 mm clearance the results are

| Conductors | Without support | With support | Fractional change |
| --- | ---: | ---: | ---: |
| Perfect | 357.793 − j932.737 Ω | 357.849 − j931.985 Ω | 0.0755% |
| Copper | 360.367 − j914.714 Ω | 360.414 − j913.954 Ω | 0.0775% |

The comparison uses $|Z-Z_0|/|Z_0|$ with the same antenna and material
for each baseline. At 1 W accepted, the copper calculation assigns
36.49 mW to the doublet including its feeder and 9.51 µW to the support.
None of the [25 sampled clearances from 2 m to 50 mm](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#ladder-line)
produced a 5% change.

### Where does the impedance change reach 5%?

Moving the support much closer changes the answer. A [second search](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#below-50-mm)
using the derivative of the impedance change put the crossing near
**4.44 mm** for perfect conductors. At that gap the feed impedance is
360.58 − j882.85 Ω. Each additional tenth of a millimetre reduces the
change by about 0.11 percentage points locally.
At the same gap, the [independent support model](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/wirecheck/few.md)
gives 5.0008% against Antsolve’s 5.0015%. Both calculations put the
closer point above 5% and the farther one below it.

![Cross section of the two feeder wires and support. The impedance change falls from 5.256% to 4.765% as the gap widens from 4.218 to 4.662 mm.](figures/clearance.svg)

Reproduce the central prediction with

```sh
python examples/feeder_clearance.py --refine --pec --gap-mm 4.44 --support-order 9
```

Keep angular order 9 on the support for this comparison. The
coarsest mesh misses the crossing altogether. Omit `--pec` to estimate
the effect of copper at the same gap. The change rises to 5.14% and
the support dissipates about 0.87 mW per watt accepted. These values
apply to this floating tube in free space. Grounding the tube or
connecting a feed cable would change the physical problem.

### Describe a bend

`TubePath` starts at the center of the first ring and follows a
tangent. This example rises vertically, then turns toward positive x.
The centerline radius of the turn is 10 mm. The wire radius is 1 mm.

```python
from antsolve.solvers.joint import TubePath

path = TubePath((0, 0, 0), (0, 0, 1))
path.line(0.20, 12).line(0.025, 4, drive=True).line(0.015, 4)
path.arc(0.010, (1, 0, 0), 6).line(0.24, 16)
feed = path.port(radius=0.001, m=2)
```

Use `.tube(radius, m=...)` to create an undriven tube. Pass it through
`passive_metals=(mast,)`. Call `system.without_passive_metals().solve()`
for the bare antenna. Both systems reuse unchanged interactions.

A straight section takes a length and a panel count. `grading=2` places
more cuts near the beginning and `grading=-2` places them near the end.
An arc takes the centerline radius, outgoing tangent and panel count.
The shorter circular turn must have a well-defined plane. Split a
half-circle into two quarter turns. Mark exactly one straight section
for `.port`. This imposes a distributed voltage on continuous metal.
For a physical gap between two straight, flat-ended rods see
[the dipole calculation](insulation.md). Neither source includes
the geometry of an actual connector or balun.

### Close a loop of round wire

This square loop has four 40 mm straight sections joined by 6 mm
radius bends. Its centerline length is $160 + 12\pi$ mm. Drive the
central 4 mm of the first side with 1 V peak along positive x.

```python
from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath, ring_current

east = (1, 0, 0)
path = TubePath((-0.020, 0, 0), east)
path.line(0.018, 4).line(0.004, 4, drive=True).line(0.018, 4)
for direction in ((0, 1, 0), (-1, 0, 0), (0, -1, 0)):
    path.arc(0.006, direction, 4).line(0.040, 8)
path.arc(0.006, east, 4)
feed = path.port(radius=0.0009, m=1, closed=True)
state = DefaultSolver().solve_surfaces(feed, frequency_hz=1.5e9, order=6)
loop = state.currents[0]
print(state.impedance.item(), ring_current(loop, 0, 0).item())
```

The last arc returns to the starting point and tangent. `closed=True`
joins the first and last rings without adding any length. All angular
components of the axial current cross this seam continuously. The
current printed above equals `ring_current(loop, loop.surface.panels - 1, 1)`.
The port current is the average over the driven span. For a passive
loop use `path.tube(radius=0.0009, m=1, closed=True)` instead.

The transported transverse axes must also return to their starting
directions. This holds for smooth planar loops. A three-dimensional
route that rotates these axes on return is rejected. Each bend radius
must exceed the wire's outer radius, including any insulation. Keep
nonadjacent spans apart. Omitting `closed=True` requests two open rims,
so coincident endpoints fail the clearance check.

## Put insulation on a round conductor

Import `Jacket` from `antsolve.solvers.joint` and pass
`jacket=Jacket(outer_radius=0.0015, epsilon_r=2.3-0.01j)` to `solve`.
By default the plastic follows the entire tube, including bends and the
driven span. For several metal bodies give one entry per body in metal order.
For instance, `jacket=(cover, None)` leaves the second conductor bare.
The jacket moves with its metal. Do not add a translation for it.

The [insulated doublet](insulated-doublet.md) shows how to vary thickness
and wall clearance together. This calculation uses a thin-layer model
for driven antennas. To expose metal or leave a layer of air under
the insulation, [align the panel cuts](insulation.md#insulation-on-a-routed-tube)
with the two ends of each sleeve before preparing the solve.

## What does a second block change?

A half-metre dipole faces a square reflector. There is room for two
80 mm cubes between them. With A present, how much does adding B
change the feed impedance?

Run `python examples/two_blocks.py --refine`. The [example](../examples/two_blocks.py)
prepares the same faceted dipole as the [single-block study](dielectrics.md)
and supplies both boundaries in `solids=(a, b)`. Use
`system.solve(epsilon_r=(2 - 0.2j, 3 - 0.1j))` for the pair.
`system.without_solid(1).solve(epsilon_r=2 - 0.2j)` keeps only A.
With no index, `without_solid()` removes both boundaries.

| Change | Added feed impedance |
| --- | ---: |
| Add B to the bare antenna | 0.39135 + j1.12194 Ω |
| Add B with A present | 0.41754 + j1.03146 Ω |
| Difference due to the interaction | **0.02619 − j0.09048 Ω** |

An independent calculation using fields **inside** the materials
[reproduced the interaction within 0.20%](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#two-blocks).
At 1 V peak, `state.absorbed_powers()` gives 27.19 µW in A and 1.96 µW
in B. `absorbed_power()` sums the heat in the detached solids.

If the two materials share a face, describe a single
[layered block](material-interfaces.md). The field at the join depends
on both materials. Inserting an air gap changes the experiment.

## Where does the current cross a joint?

When a pipe joins a metal box, current spreads over the roof. Use
[`bonded_rod`](bond.md) to join the two meshes around a hole in the
roof. A [tube profile or junction](tube-junctions.md) resolves the
shoulder of a telescoping element, a weld or a branching hub. These
conductors use triangular metal faces. Use [the coaxial feed](coaxial-feed.md)
when the important dimensions are the pin, the aperture and the position
of the voltage reference plane on a rotationally symmetric monopole.

## Keep the physical and numerical choices separate

- **Body order.** Give a `Port` or a sequence of ports to `prepare_surfaces`.
  For multiple drives on one conductor, reuse the same surface object in
  each `Port(surface, drive)`. A drive specifies a real electric field in
  V/m per peak volt, with one axial value per tube panel or three Cartesian
  components per triangle. Give `shifts` in metres, one row per distinct
  driven conductor in order of first appearance, then each passive metal,
  then each solid. Conductivity, jackets, `conductor_losses` and
  `jacket_losses` follow the metal order. `epsilon_r` and
  `absorbed_powers()` follow the solid order. A `LayeredBox` takes
  one permittivity per slab and returns one total absorbed power.
- **Materials.** Use `None` for perfect metal or a fixed conductivity in
  S/m for a nonmagnetic round wire. A mixture can use `(58e6, None)`.
  Both wire radius and inner bend radius must span at least 20 skin depths,
  $ka$ must be at most 0.2 and conduction must dominate displacement
  current. The approximation assumes thick metal and slow variation over
  a skin depth. Each dielectric region is homogeneous, isotropic and nonmagnetic,
  with positive real and nonpositive imaginary permittivity for $e^{j\omega t}$.
- **Resolution.** On each round tube `m` retains angular orders 0 through
  `m`, up to 9. Refine along the tube, around it and in integration order
  separately. Compare the answer and its derivative. Narrow gaps can need
  more angular orders than the model supports. See [resolution and memory](dielectrics.md#check-resolution-before-trusting-a-gradient).
- **Power.** Check that `accepted_power` agrees with `power_split().total`
  plus `dissipated_power()` for a driven
  solution. Sum complex fields before forming radiation. There is no unique
  allocation of interference power to individual pieces of wire.
  For [local flux](dielectrics.md#account-for-the-power), increase the
  integration order independently, especially near a conductor.
- **Derivatives.** Change rigid placement, complex peak voltages,
  jacket outer radii and relative permittivities on a fixed mesh. PyTorch differentiates the
  currents, far fields and powers. Near fields and box flux are forward
  diagnostics. General shape changes, conductivity and frequency are fixed
  during differentiation.
- **Geometry.** Leave positive air gaps between bodies and above any
  [ground interface](feeder-site.md#follow-the-power-into-the-ground).
  The solver reserves tube interiors and can reject a very close clearance
  it cannot establish. To [close a wire loop](#close-a-loop-of-round-wire),
  join the ends of one tangent path with `closed=True`. Represent physical
  contacts inside one of the joined meshes described above. Arbitrary
  contact between separate bodies, buried wires, nested solids, closed metal
  cavities and internal dielectric field samples remain outside this
  interface. Use the [deck and wire interfaces](solver-interface.md)
  independently.

## Compare the quantity you care about

Use [`subdivide_tube`](ladder-fed-doublet.md#refine-the-wire-beside-the-wall)
before preparation to split all or part of a `RoundTube`. It accepts
a tube, a port or a group of ports on one conductor. For several ports,
pass them together so they still share one surface. Supply a positive
integer for the whole path or one integer per current panel. Every
child inherits its parent's electric field in V/m. The integral of the
field and the length of its support both stay fixed. Closed loops
retain their periodic seam and circular bends retain their radius.

A mesh can give a stable feed impedance while the effect of adding
a wall is still changing. On a [7.1 MHz doublet](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/reliability/README.md),
the first refinement moved the total impedance by 0.0076% and the
change due to the wall by **13.6%**. Compare loaded minus bare at
every resolution if the wall is the question.

Use `check_refinement` with measurements from the same physical setup.
Here are three heat predictions from a separate sequence that places
more cells near the line. The values are in nanowatts.

```python
from antsolve.solvers.refinement import RefinementSample, Tolerance, check_refinement

heat = [(1763, 9.80419), (2507, 9.85403), (2915, 9.87513)]
samples = [
    RefinementSample(n, setup="7.1 MHz doublet, 1 V, wall 200 mm away",
                     values={"heat_nW": value})
    for n, value in heat
]
report = check_refinement(samples, tolerances={
    "heat_nW": Tolerance(absolute=0.005, relative=0.005)
})
print(report.unresolved)  # ('heat_nW',)
```

The two changes are 0.506% and 0.214%. Only the second falls within
the requested 0.5% or 0.005 nW. Each named quantity needs two successive
final steps within tolerance. A relative limit uses the larger of the
two magnitudes. A nonfinite value anywhere leaves the quantity unresolved.
Inspect `report.changes["heat_nW"]` for the individual changes and any
sign reversals. For a complex number, supply an additional real component
if its sign matters.

The level must increase. The setup string records your assertion that
geometry, materials, feed, frequencies, units and reference planes stayed
fixed. The checker reads scalar results, detaches tensors and leaves
the choice of the next mesh to you. Even two small changes can hide a
bias shared by all three meshes.

## Check the field on one stretch of wire

An undriven perfect conductor requires zero tangential electric field.
Measure the residual on a straight span of a round tube in a transmitting
solution in free space.

```python
from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole

port = round_dipole((0, 0, -0.5), (0, 0, 0.5), 0.0024, 0.04,
                    m=0, arm=4, parts=1, grading=1)
state = DefaultSolver().solve_surfaces(port, frequency_hz=145e6, order=6)
field = state.pec_residual(1)
print(field.total_v_m, field.ring_change_v_m, field.omitted_v_m)
```

Panel indices are zero based, in path order. Give one index or a
consecutive sequence, and `body` to select a different conductor.
On a closed wire the sequence can continue from the last panel to panel zero.
The span and its immediate neighbours must be straight, perfectly
conducting and undriven. The check needs clear air out to 1.02 times
the wire radius. Use fixed inputs or `torch.no_grad()`.

* `total_v_m` is the surface RMS of the peak tangential field,
  combining `axial_v_m` and `hoop_v_m`. The estimator reconstructs
  the field near panel seams. `omitted_v_m` is the part above the
  retained angular orders, already included in the total.
* `ring_change_v_m` and `angle_change_v_m` measure sensitivity to
  doubling each sample count. Increase `rings` and `angles` if these
  changes matter. `approach_change_v_m` compares two extrapolations
  from the air to the surface.
* Compare the same physical span on different meshes. In the
  [ladder-line check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/local/README.md) adding a
  second angular harmonic reduced the omitted part from 30.63 to
  0.59 mV/m while the feed impedance changed by only 0.000085 Ω.
  This local diagnostic has no universal conversion to impedance error.

## Check the dielectric response

A body with the properties of air should have little effect. A stronger
check asks what happens when its permittivity increases slightly.
On a [71 kHz wall calculation](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/static/README.md)
a small integration error reversed the sign of that change, even though
the computed currents satisfied the matrix equations very closely.

Antsolve now enforces the vanishing static magnetic coupling between
currents that circulate around mesh vertices on a closed dielectric
surface. In a [driven assembly with two lossy bodies](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/loops/README.md),
increasing integration order changed resistance by 0.009% with this
correction, down from 27%. The correction leaves genuine circulating
paths around holes intact. It cannot remedy a coarse spatial mesh.
Vary integration order and mesh spacing independently.
