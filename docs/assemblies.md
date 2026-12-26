# Nearby conductors and materials

Two copper wires 2 mm in diameter run side by side with 0.2 mm of air between
them. Drive them in phase and they radiate **99.9%** of the power they
accept. Reverse one drive and **95.2% goes into heating the wires**.
The geometry, frequency and drive magnitudes are identical.

Those are predictions for the short pair below. The opposing currents
largely cancel in the far field and crowd toward the gap. To capture
both effects, Antsolve solves for the currents **around** each conductor
as well as along it.

Use the surface solver when wire thickness, bends, separate drives or
nearby materials affect the answer. It runs in double precision on
the CPU. The first solve can take longer while Numba compiles the
routines that the model needs. Later runs reuse the compiled code
where a writable cache is available. If the installation is read-only,
you can set `NUMBA_CACHE_DIR` to a writable directory.

Run the `examples/` scripts from the root of the source archive or
checkout with Antsolve installed.

| Model | Guide |
| --- | --- |
| Wire lengths, feeds and loads | [Wire designs](design.md) |
| Bent, jacketed wire | [Doublet and wall](insulated-doublet.md) |
| Bare feeder, soil and common current | [Feeder currents and ground loss](feeder-site.md) |
| Pipe, metal boom and mast | [Routes and mounts](installations.md) · [Choose rod lengths](installed-yagi.md) |
| Whip, exterior shield and source case | [Coax routes and choke impedance](roof-coax.md) |
| Detached dielectric or materials in contact | [Place a block](dielectrics.md) · [Adjoining materials](material-interfaces.md) |
| Metal joint or feed aperture | [Rod bonded to a box](bond.md) · [Stepped tubes](tube-junctions.md) · [Coaxial feed](coaxial-feed.md) |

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
Use `.impedance` on a driven one-port model. On this two-port model
it raises an error even with `voltage=(1, 0)`. With port 2 shorted,
`1 / pair.admittance_matrix()[0, 0]` gives the input impedance at port 1.

The [cylinder comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#close-wires) checks the perfect-metal limit.
For finite conductivity also check [angular resolution](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/loss/README.md).

## A ladder line beside a support

A 12 m floating tube runs parallel to one leg of the [7.1 MHz doublet](insulated-doublet.md).
The [clearance example](../examples/feeder_clearance.py) uses bare wire
in free space. Measure the gap between metal surfaces. Run
`python examples/feeder_clearance.py --refine`. Add `--pec` for perfect
conductors. At 50 mm clearance the fractional change is $|Z-Z_0|/|Z_0|$,
with $Z_0$ taken without the tube.

| Conductors | Without support | With support | Fractional change |
| --- | ---: | ---: | ---: |
| Perfect | 357.793 − j932.737 Ω | 357.849 − j931.985 Ω | 0.0755% |
| Copper | 360.367 − j914.714 Ω | 360.414 − j913.954 Ω | 0.0775% |

### Where does the impedance change reach 5%?

Moving the support much closer changes the answer. A [second search](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/assembly/README.md#below-50-mm)
using the derivative of the impedance change put the crossing near
**4.44 mm** for perfect conductors. At that gap the feed impedance is
360.58 − j882.85 Ω. Each additional tenth of a millimetre reduces the
change by about 0.11 percentage points locally.
See the [independent check of coupling to the support](validation.md#does-a-gradient-predict-the-right-clearance).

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

`TubePath` starts at the center of the first ring. Here the centerline
rises vertically and turns toward +x on a 10 mm radius.

```python
from antsolve.solvers.joint import TubePath

path = TubePath((0, 0, 0), (0, 0, 1))
path.line(0.20, 12).line(0.025, 4, drive=True).line(0.015, 4)
path.arc(0.010, (1, 0, 0), 6).line(0.24, 16)
feed = path.port(radius=0.001, m=2)
```

Each line takes a length and panel count. `grading=2` concentrates cuts
at the start and `grading=-2` at the end. Give an arc its radius, outgoing
tangent and panel count. Split a half-circle into two quarter turns.

Mark one straight section for `.port`. The voltage acts on continuous
metal. See [the straight dipole](insulation.md) for a physical gap.
Build a passive tube with `.tube(radius, m=...)` and supply it through
`passive_metals=(mast,)`. Call `system.without_passive_metals().solve()`
to reuse unchanged interactions.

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

`closed=True` joins coincident end rings at the same tangent and
transverse orientation. A smooth planar loop satisfies both conditions.
Open rims must stay apart. Each bend radius must exceed the outer
radius including insulation. Keep nonadjacent spans apart.

Current crosses the seam continuously. Compare the printed value with
`ring_current(loop, loop.surface.panels - 1, 1)`. The port current is
averaged over the drive. For a passive loop use
`path.tube(radius=0.0009, m=1, closed=True)`.

### Lower the angular order away from the action

When the first body is one continuous round tube, `prepare_surfaces` and
`solve_surfaces` accept `modes=` with one highest angular order per path
section. Every `.line` and `.arc` call is a section, in path order. The
bent feed above has five, so `modes=(0, 2, 2, 2, 0)` keeps only the net
axial current on its two long runs. Each entry is an integer from 0 to
the tube's own `m`.

A ring between two sections keeps the lower of their orders. The memory
estimates still count the unknowns of the full tube. A reduced profile
cannot carry a jacket and other bodies always keep their own order.

A section at order 0 is the same approximation as a tube built with
`m=0`. It cannot represent current that is uneven around the wire. It
also drops the uniform hoop current that circulates around the wire,
even when the tube's own `m` is higher. Entries from 1 keep that hoop
current. A magnetic field along the section's axis drives it, as beside
a skew conductor, and power balance can stay near one without it.
Near a bend, a second conductor or a dielectric the uneven current can
matter too. Start such sections at 1. Then solve again with the full
order there and with finer panels, and compare the quantity you need.
No fixed order is right for every layout.

## Put insulation on a round conductor

For the single loop above, import `Jacket` from `antsolve.solvers.joint`.
Pass `jacket=Jacket(outer_radius=0.0015, epsilon_r=2.3-0.01j)` to
`solve_surfaces`. The jacket moves with the metal and normally covers
the bends and driven span.

For the opening pair, the centers are 2.2 mm apart and each metal
radius is 1 mm. With the second wire bare, keep the first jacket’s
outer radius below 1.2 mm. Try `cover = Jacket(0.0011, 2.3-0.01j)`
and `pair.solve(voltage=(1, -1), jacket=(cover, None))` at fixed spacing.
Adding this jacket to the original spacing derivative exceeds the
[default 4 GiB estimate](dielectrics.md#check-resolution-before-trusting-a-gradient).
See [thin-layer limits](insulated-doublet.md#when-to-trust-the-approximation)
and [aligning exposed sections](insulation.md#insulation-on-a-routed-tube).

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

Use [`bonded_rod`](bond.md) for current flowing from a rod onto a
roof around an opening. A [tube profile or junction](tube-junctions.md)
resolves a shoulder or branch. For a symmetric monopole with a feed pin,
aperture and calibration plane, use [the coaxial model](coaxial-feed.md).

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
  The [grounded box](bond.md#choose-the-return-conductor) has its own
  model for contact with a perfect plane.
  The solver reserves tube interiors and can reject a very close clearance
  it cannot establish. To [close a wire loop](#close-a-loop-of-round-wire),
  join the ends of one tangent path with `closed=True`. Represent physical
  contacts inside one of the joined meshes described above. Arbitrary
  contact between separate bodies, buried wires, nested solids, closed metal
  cavities and internal dielectric field samples remain outside this
  interface. Use the [deck and wire interfaces](solver-interface.md)
  independently.

## Compare the quantity you care about

[`subdivide_tube`](insulated-doublet.md#refine-the-wire-beside-the-wall)
splits a tube or port before preparation. Pass ports on a shared surface
together. Give a positive integer for every panel or one for the whole
path. Each child inherits its parent's field in V/m. Drive width and
voltage, closed seams and bend radii stay fixed.

The first refinement of a [7.1 MHz doublet](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/reliability/README.md)
changed the total impedance by 0.0076% but the wall contribution by
**13.6%**. Compare loaded minus bare on each mesh. Here is a second
sequence for wall heating in nanowatts.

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

The two changes are 0.506% and 0.214%. Only the second meets the
requested 0.5% or 0.005 nW. Each quantity needs **two successive**
final steps within tolerance. The relative limit uses the larger
magnitude. A nonfinite value leaves the quantity unresolved.

Inspect `report.changes["heat_nW"]` for sign reversals. Supply the real
component separately if its sign matters. Increase the level each time.
The setup string records your assertion that geometry, materials, feed,
frequencies, units and reference planes stayed fixed. Agreement cannot
detect bias shared by all meshes.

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

Replace the material with air, then increase its permittivity slightly.
At [71 kHz](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/static/README.md) a small integration error once
reversed the sign of this change. The surface solver enforces zero
static magnetic coupling between local currents circulating around mesh
vertices. It preserves current paths around holes. In [two lossy bodies](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/lab/loops/README.md),
the resistance change with integration order fell from 27% to 0.009%.
Vary both integration order and mesh spacing independently.
