# Antenna design with Python and PyTorch

Use `antsolve.design` to describe the physical conductors and differentiate a measurement. Run the examples in order with Antsolve installed. To install from a source archive or checkout, run `python -m pip install .` in its root directory.

Use round wires, one voltage source and optional series components. Choose free space, a perfect conductor or homogeneous soil. For soil, Python supports both the [reflection and Sommerfeld calculations](#which-ground-calculation). Use [decks](backend.md) for NEC patches, networks or incident waves.

For several feeds, current around a bent wire or detached dielectric
objects, use [Antsolve's surface calculation](assemblies.md) on
Linux or macOS with a C++17 compiler.
It has its own geometry and lets you differentiate the response to
changes in the drive, body positions, [jacket thickness](insulated-doublet.md)
and relative permittivities.
It also resolves [power transmitted into the ground](feeder-site.md).
The [ladder-fed doublet](insulated-doublet.md) shows how to specify
both feeder wires, add insulation and move a wall beside them.
Use [the dipole calculation](insulation.md) for a finite jacket
touching a straight conductor or a physical gap between rods.

`solve` runs [Antsolve](solver-interface.md) by default. To reproduce a historical calculation with the same geometry, call `antsolve.compat.solve`. Both return a `Solution` with the solver name, requested mesh and internal subdivision setting.

## What impedance will the tuner see?

Here a bare pair runs from the shack at z = 2 m to a guide at z = 11 m, then to separate joints on the two arms at z = 15 m. The wires are 100 mm apart. Moving the guide changes the line length. The voltage source stays across the shack terminals.

```python
import torch
from antsolve.design import Point, Soil, Voltage, mesh_for, solve, wire

def doublet(arm=10.0, guide_x=3.0):
    def pair(x, z):
        return Point(x, -0.05, z), Point(x, 0.05, z)

    a, b = pair(3, 2)
    ga, gb = pair(guide_x, 11)
    left, right = pair(0, 15)
    wires = {
        "line_a": wire(a, ga, left, radius=0.001),
        "line_b": wire(b, gb, right, radius=0.001),
        "left": wire(left, Point(-arm, -0.05, 15), radius=0.001),
        "right": wire(right, Point(arm, 0.05, 15), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b, peak_v=1)

wires, source = doublet()
soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
hz = [7.1e6, 14.2e6, 28.4e6]
mesh = mesh_for(wires, source, max_length_m=1.0)
station = solve(wires, source, ground=soil, frequency_hz=hz, mesh=mesh)
print(station.impedance_ohm)
```

Expect about 409.83 − j1143.80 Ω, 78.13 − j306.87 Ω and 115.38 + j250.07 Ω at the shack. On the same 7.1 MHz layout with a 0.25 m limit the first impedance is 409.78 − j1143.66 Ω. Whether a tuner can match these loads depends on its operating limits.

* Coordinates, radii and lengths are in metres. Use real numbers or scalar CPU tensors. Use float64 trainable parameters to retain input precision. Every wire follows its points in order, with a uniform radius.
* Share a `Point` to make a joint. A bend or tap needs a point. Sharing only `guide_x` moves both conductors without connecting them. The solver allows common mode on this pair. Independent points in contact, unintended crossings and ground contact are errors.
* `Voltage` rises from minus to plus. Its straight driven span is the current numerical approximation to the physical feed. Do not add a passive wire across it. The solver infers its radius from matching fixed radii or a single shared radius parameter. Specify `radius=` for differing or independently trainable radii.
* Omit `ground` for free space. With `Soil(...)` or `PerfectGround()`, all conductors must clear the plane at z = 0. Ground properties and the complex peak voltage are fixed inputs.
* To add a series component to this drive, import `SeriesLoad` from `antsolve.design` and pass `loads=[SeriesLoad(source.minus, source.plus, resistance_ohm=2, inductance_h=63e-9)]` to `solve` with that same `source`. To load a wire leg, reuse its two original `Point` objects. Component values are fixed and apply to the entire span however you cut it. The [loaded dipole](../examples/tune_loaded_dipole.py) shows how to compute winding loss.

### Which ground calculation?

`Soil` specifies the material. The `ground_model` keyword chooses how to
calculate its effect on the wire currents. Both solvers accept both options.

* `ground_model="reflection"` is the default and corresponds to `GN 0`.
  It supports derivatives with respect to frequency as well as geometry.
  The example above uses this faster approximation.
* Use `ground_model="sommerfeld"` for the `GN 2` calculation, particularly
  for low wires. You can sweep fixed frequencies and differentiate with
  respect to geometry. The Python design API builds a matching ground
  table at each frequency. A deck retains its own table lifetime rules.

For example, run `solve(wires, source, ground=soil, ground_model="sommerfeld", frequency_hz=hz, mesh=mesh)`.
Use the same keyword in `optimize_mesh`. The result records the calculation
as `station.ground_model`. It is `None` for free space and perfect ground.

In a [low horizontal dipole](diagnostics.md#low-wires-over-soil) check,
the simpler approximation missed impedance by 12% even on a stable mesh.
A mesh comparison requires the same ground calculation on both cuts.

## Which way does it radiate?

```python
azimuth = torch.tensor([60, 90])
elevation = torch.arange(91)
cuts = dict(azimuth_deg=azimuth[:, None], elevation_deg=elevation)
gain = station.gain(**cuts)
rE_theta, rE_phi = station.far_field(**cuts)
peak, i = gain.max(dim=-1)
print(10 * peak.log10(), elevation[i])
```

The gain array has shape `(3, 2, 91)`. At 7.1 MHz the 90° cut peaks at about 6.10 dBi and 39° elevation on this grid. Azimuth runs from +x toward +y. Elevation above the xy plane ranges from −90° to 90° in free space and from 0° to 90° over ground. Equal-shaped angle inputs give paired directions. Use a singleton axis as above for a grid.

A `Solution` binds the drive, geometry, frequencies and currents together. New angles reuse the same solution. Results are CPU float64 or complex128 tensors. A scalar frequency has shape `()` and a vector has shape `(F,)`, even for one element.

| Measurement | Units and shape |
| --- | --- |
| `impedance_ohm`, `feed_current_a`, `accepted_power_w` | Complex Ω, complex peak A and signed average W, each with the frequency shape |
| `load_loss_w` | Total average power dissipated in series components in W, with the frequency shape |
| `segment_currents_a` | Complex peak A along the named routes at segment centers. The last axis follows `mesh.segments` and includes the voltage span |
| `far_field(...)` | Pair of complex rE components in volts. The broadcast angle shape follows the frequency shape |
| `gain(...)` | Linear total power gain relative to accepted power, with the same axes as each rE component |

Nonpositive power stays visible. Gain requires positive accepted power at every requested frequency. Inspect the problematic frequencies separately with the same mesh. Invalid physical inputs and nonfinite measurements raise errors.

## Keep the cuts fixed while changing dimensions

```python
x = torch.tensor([10.0, 3.0], dtype=torch.float64, requires_grad=True)
trial = solve(*doublet(arm=x[0], guide_x=x[1]), ground=soil, frequency_hz=hz, mesh=mesh)
score = trial.gain(azimuth_deg=60, elevation_deg=15).mean()
gradient, = torch.autograd.grad(score, x)
print(gradient)
```

The initial slopes of mean linear gain are about +0.173 per metre of arm length and −0.0388 per metre of guide displacement. Rebuild the points on each step. Derivatives are local to these cuts. In a [separate NEC-2 study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/switch.md), moving the guide about 0.12 mm crossed the one-wavelength cutoff. The default solver has no such cutoff here.

* `mesh_for(..., max_length_m=...)` cuts each ordinary straight leg uniformly at the initial geometry. For exact counts use `counts={"line_a": (9, 5), "line_b": (9, 5), "left": (10,), "right": (10,)}` instead. Use a positive integer for each leg. The voltage span defaults to one part. With `drive_parts=k` it gets k equal pieces, each with V/k. Use `feed_current_a` and `impedance_ohm` for the port. NEC-2 samples the centre of each driven piece. Antsolve uses the mean current over each piece. The mesh records sharp bends and branches so the local integration intervals stay fixed as you move the points. Rebuild the mesh if you add joints or want to reconsider the cuts. [Internal subdivision](solver-interface.md) can also change the sampled currents.
* `mesh.routes` records named paths, joint indices and counts. `mesh.segments` gives the wire, zero-based leg and fractional start and end of each oriented segment. The drive uses `wire=None`. Public endpoints remain relative to route order. Keep names, orientations, shared joints and terminal order consistent.
* Supplying `mesh=` fixes cuts and stretches the pieces as the geometry changes. Rebuild the mesh for a change in connectivity. If you omit the mesh, `solve` uses `max_length_m` or 1/40 of the shortest wavelength in the call as an initial limit. Adding frequencies can change that default. Initial cuts give no stability guarantee.
* `station.wires` and `station.source` give a detached physical snapshot, including the resolved drive radius and shared joints. Keep the original parameterized function for differentiation.
* You can also apply `torch.func.grad`, `jacrev`, `jacfwd` or `jvp` to a function that builds the points and returns a real measurement on fixed cuts. If two adjoining radii can vary independently, equal starting values leave the drive radius ambiguous. Set `Voltage(..., radius=...)` to a constant or the specific parameter the drive should follow.

To repeat a calculation, use the same solver and all the recorded settings. Omitting `ground_model` would silently switch a Sommerfeld calculation to the default reflection model. For the Antsolve example above, run

```python
repeated = solve(
    station.wires, station.source, mesh=station.mesh,
    frequency_hz=station.frequency_hz, loads=station.loads,
    ground=station.ground, ground_model=station.ground_model,
    subdivisions=station.subdivisions,
)
torch.testing.assert_close(repeated.impedance_ohm, station.impedance_ohm)
```

For a [cut list with tolerances](tolerances.md), put the physical dimensions in a tensor measured in millimetres. A derivative with respect to a bounded optimizer variable depends on the chosen bounds. Differentiating with respect to the actual lengths and positions gives a slope you can use at the workbench.

## Check the numerical result separately

The wire checks below come from `antsolve.design.diagnostics` and
detach their results from autograd. For differentiable power checks
on wire, axial and surface solutions, use [`from antsolve import diagnostics`](diagnostics.md#which-terms-enter-the-power-check).

```python
from antsolve.design.diagnostics import mesh_change, power_balance, surface_ring

spot = solve(station.wires, station.source, ground=soil, frequency_hz=hz[0], mesh=mesh)
finer = mesh.subdivide(wire_factor=2)
fine = solve(station.wires, station.source, ground=soil, frequency_hz=hz[0], mesh=finer)
change = mesh_change(spot, fine, azimuth_deg=60, elevation_deg=15)
print(mesh.segment_count, finer.segment_count, change.delta_impedance_ohm, change.delta_gain)
ring = surface_ring(spot, wire="line_a", leg=1, position_m=2.5)

free = solve(station.wires, station.source, frequency_hz=hz, mesh=mesh)
balance = power_balance(free, orders=(24, 48))
print(balance.residual_w, balance.quadrature_change_w)
```

The first mesh has 49 segments. Doubling the ordinary counts gives 97, including the original single driven segment. At 7.1 MHz that changes the shack impedance by about −0.035 + j0.085 Ω and the linear gain in this direction by −0.0000009. Use `mesh.subdivide(drive_factor=2)` to split only the drive, or set both factors to double both. Each positive integer factor multiplies the current counts and defaults to one.

Subdivision leaves the original mesh unchanged. The next solve checks the new cuts against the actual geometry. A `antsolve.design.MeshContactError` means distinct nodes fall within the numerical contact tolerance on those cuts. Check the layout and try another mesh. Physical intersections raise a separate input error.

`mesh_change` requires the same solver, physical layout, drive, loads, ground model and frequencies. Deltas are second minus first. The comparison retains both meshes, frequencies and broadcast directions. `delta_gain` is in linear units and is `None` if either solution has nonpositive accepted power anywhere in the sweep. The signed port and complex field differences remain available.

`surface_ring` samples fields around a passive leg at a distance from its start in metres. It takes one scalar frequency and requires clearance from the joints and neighbouring wires. See [diagnostic definitions](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/diagnostics.md).

`power_balance` integrates the far field over a sphere in free space or the upper hemisphere above perfect ground. The residual is integrated far power plus component loss minus accepted power. Power entering soil would need a separate measurement. The quadrature change is the higher-order integral minus the lower-order one. The free-space copy has a different power budget from the antenna over soil. Keep changes in impedance and gain separate from violations of conservation. A historical NEC-2 [doublet check](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/diagnostics.md#what-a-mesh-study-can-establish) found a 6.52% deficit despite a 0.28% impedance change.

Over soil, check a different question. Can the antenna supply the power
radiated into the air? The field above passive ground cannot carry more
power than the source supplies after component losses.

```python
from antsolve.design.diagnostics import air_power

air = air_power(station, orders=(24, 48))
print(air.available_w, air.upward_w, air.excess_w)
print(air.minimum_order, air.quadrature_change_w)
print(air.nonpositive_input, air.exceeds_bound)
```

`excess_w` is upward radiation minus available power. A negative value
leaves room for ground loss. It cannot tell you how much the soil actually
absorbs. Check `nonpositive_input` separately before interpreting the bound.

At order `n` the integral uses `n` elevations and `2n` azimuths. Increase
both orders if the finer order is below `minimum_order` at any frequency,
or if the integral still changes appreciably. The suggested order grows
with the electrical size of the antenna and its image. With positive input
and enough angular samples, `exceeds_bound` flags an excess larger than
`tolerance_w`, the greatest of 0.1% of the available power magnitude,
four times the absolute change between orders and an allowance for
roundoff. [Automatic warnings](diagnostics.md#low-wires-over-soil) cover
a subset of these cases.

Use [`optimize_mesh`](meshing.md) to choose a mesh against an observed change target before tuning dimensions. Solving on that mesh keeps it fixed. After tuning, check again with other cuts. The [geometry searches](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/design/results.md) and [mesh research](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/meshing/README.md) use the same public interface.
