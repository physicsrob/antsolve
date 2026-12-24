# Antsolve

Antsolve is an antenna simulation engine for Python. Compute feedpoint impedance, wire and surface currents, near fields and radiation patterns on the CPU with NumPy and PyTorch. Calculations use double precision. No separate NEC executable is required.

Choose either of two independent interfaces.

* **NEC-2 files.** Run a `.nec` file from the command line or read it into Python. Use the familiar text report or work directly with the numbers.
* **Python designs.** Build a wire antenna from points, conductors and a voltage source. Differentiate a measurement with respect to a dimension using PyTorch.

**Both interfaces use the same default solver.** It integrates the field equation along each wire using Galerkin testing, resolves wire ends and corners locally and accounts for the finite wire radius. To reproduce an existing NEC-2 calculation at the original segment centers, use `antsolve.compat.simulate`, `antsolve.compat.solve` or `antsolve --compat`.

The same methods are available as `DefaultSolver()` and `NEC2()`. The earlier constructor `Galerkin()` and `--solver galerkin` select the default solver. The returned method names are `"default"` and `"nec2"`. Antsolve warns about unresolved wire intersections, close parallel conductors, wire-to-patch contacts, surfaces that fail a closure check and unused trailing frequency cards. It rejects overlapping wire spans. It also checks simple passive wire models over soil for impossible power readings. Catch `antsolve.AccuracyWarning` to handle these diagnostics. Check these independently even if refining the mesh barely changes the answer.

For a restart, keep the solver, dialect and subdivisions fixed. Antsolve writes version 5 for `GN 2` wire systems without an explicit `KH`. Rerun `WG` for older saves of these systems and for Galerkin preview saves. Other Antsolve systems retain version 4. Use `antsolve.compat.read_green` or `--compat` for native and refined NEC-2 files.

For large decks use `--max-actions` to limit the total scheduled work and `--max-matrix-mib` to limit the size of a main dense matrix in Antsolve. These limits leave other allocations, including stored results, to the caller.

Antsolve can solve for current around a bent wire, coupling to a metal reflector and scattering between separate dielectric objects. Build the geometry with `antsolve.solvers.joint` and call `DefaultSolver().prepare_surfaces` to vary the drives, positions and permittivities. Measure heat in each body and differentiate the result with PyTorch. For an elevated assembly over soil use `ground=Soil(...)` and `power_split()` to follow the energy into the sky and into the soil. See `docs/assemblies.md` and `docs/feeder-site.md` in the source archive. Only these surface calculations need a C++17 compiler on Linux or macOS.

To insulate a routed conductor, pass `jacket=Jacket(outer_radius=0.0015, epsilon_r=2.3-0.01j)` to the prepared system's `solve` method. Import `Jacket` from `antsolve.solvers.joint`. By default its thin-layer approximation covers the full round tube, including the drive. Use `align_jacket` for exposed sections and `inner_radius` for an air layer. Use `jacket_losses` for heat in each covering and `dissipated_power()` for all object losses. See `docs/insulated-doublet.md` and `examples/insulated_doublet.py`.

Close a routed wire with `closed=True`. For current through a joint use `TubeProfile` for a step or taper, `welded_tubes` or `tube_hub` for branches and `bonded_rod` for a rod on a plate or box. `LayeredBox` models slabs in contact inside a finite block. `LayeredGround` represents an infinite stack over a substrate. See `docs/tube-junctions.md`, `docs/bond.md` and `docs/material-interfaces.md`.

For one straight symmetric dipole in free space, `DefaultSolver().solve_dipole` resolves the full field in the insulation, including the jacket ends. Specify either a physical air gap with a circular current source or a voltage span on a continuous tube. See `docs/insulation.md` and `examples/insulated_dipole.py` in the source archive.

For a vertical rod on an infinite plane or circular disk, `DefaultSolver().solve_monopole` resolves the coaxial opening, exposed pin and optional insulating sleeve. Give a `CoaxialFeed` from `antsolve.solvers.axial` to set the line dimensions and voltage reference plane. See `docs/coaxial-feed.md` for a measured example.

For a uniform pair of parallel round wires, `DefaultSolver().line_parameters` returns differential impedance, propagation and the heat in each jacket per metre. This quasi-TEM model accepts a different concentric jacket on each wire. Use the surface solver for a finite line with bends, radiation or common current. See `docs/line-parameters.md` and `examples/insulated_pair.py` in the source archive.

Use `from antsolve import diagnostics` to check a solution. `diagnostics.power_balance(state)` integrates the fields on two angular grids. For a NEC-2 deck, `diagnostics.pattern_power(result)` integrates a stored, complete `RP 0` pattern. Over soil, a sky-only calculation can reveal excessive radiation. It cannot measure the power entering the soil. The guide in `docs/diagnostics.md` covers power, reciprocity, passivity and changes between meshes.

Check individual predictions as you refine a mesh with `antsolve.solvers.refinement.check_refinement`. On eligible straight sections of a round perfect conductor in free space, `SurfaceSolution.pec_residual` measures how much tangential electric field remains. See `docs/assemblies.md` for the scope of this local check.

For a physical two-wire feeder, `antsolve.solvers.joint.ladder_fed_doublet`
builds a rounded conductor from two arm tips, two feed points, a rise
vector and bend radii. The two feeder currents can differ. The example
`examples/ladder_fed_doublet.py` in the source archive adds a jacket,
soil and a wall, then differentiates the feed reactance with respect to
wall clearance. This surface calculation requires a C++17 compiler.

## Run a NEC-2 file

This 49 cm vertical (`GW`) stands on perfect ground (`GN`). The program drives its base (`EX`) and requests a pattern (`RP`) at three frequencies (`FR`).

```python
from antsolve import simulate

deck = """CE Quarter-wave vertical over perfect ground
GW 1 15 0 0 0 0 0 0.49 0.003
GE 1
GN 1
FR 0 3 0 0 144 2
EX 0 1 1 0 1
RP 0 91 1 1000 0 0 1 0
EN
"""
run = simulate(deck)
for result in run.results:
    z = result.impedances[0]
    print(f"{result.frequency_mhz:.0f} MHz   {z.real:.1f} {z.imag:+.1f}j ohm")
```

At 146 MHz the predicted input impedance is **37.4 + j5.2 Ω**. Use `run.listing` for the report and `run.artifacts` for the requested files. The Python call writes nothing to disk. To run an existing file, pass its contents to `simulate` as text or bytes.

From the command line, use a new name for each report. The runner refuses to overwrite existing files.

```sh
antsolve antenna.nec -o antenna.out
antsolve --compat antenna.nec -o historical.out
```

The default free-field dialect follows NEC2DX. For January 1981 fixed columns, supply the original bytes with `dialect="fixed-bz"` or use `--dialect fixed-bz`. The interpreter supports a subset of wire, surface and mixed programs. Unsupported combinations can raise `antsolve.Unsupported`. Report banners, timings and final digits can differ from the historical programs.

## Design a wire antenna in Python

What happens to low-angle gain if you raise a horizontal dipole on the 20-metre band? Define the height as a parameter and hold the wire lengths, feed and mesh fixed. Distances are in metres and frequency is in Hz.

```python
import torch
from antsolve import DefaultSolver
from antsolve.design import Point, Soil, Voltage, mesh_for, wire

def dipole(height):
    a, b = Point(-0.025, 0, height), Point(0.025, 0, height)
    wires = {
        "left": wire(Point(-5, 0, height), a, radius=0.001),
        "right": wire(b, Point(5, 0, height), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

solver = DefaultSolver()
soil = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
mesh = mesh_for(*dipole(6), max_length_m=0.25)

def gain_dbi(height, elevation):
    antenna = solver.solve(*dipole(height), mesh=mesh, ground=soil, frequency_hz=14.2e6)
    gain = antenna.gain(azimuth_deg=90, elevation_deg=elevation)
    return 10 * gain.log10()

for height in (6, 12):
    print(f"{height} m   {gain_dbi(height, 15):.1f} dBi")

h = torch.tensor(12.0, dtype=torch.float64, requires_grad=True)
slope, = torch.autograd.grad(gain_dbi(h, 15), h)
print(f"{slope.item():+.2f} dB per metre")
```

At 15° elevation the gain increases from **0.2 dBi** to **6.3 dBi**. At 12 m its local rate of change is **+0.58 dB per metre**. Gain is relative to accepted power. Azimuth runs from +x toward +y and elevation is measured from the horizon. Here 90° azimuth looks broadside to the wire.

The Python design interface covers round wires, one voltage source, series components, free space, perfect ground and homogeneous soil. Reuse a `Point` wherever two conductors join. Differentiate with a fixed connection graph and mesh. To check the same design with NEC-2, import `NEC2` and replace `solver = DefaultSolver()` with `solver = NEC2()`.

With `Soil`, the default is `ground_model="reflection"`, equivalent to the `GN 0` approximation. For low wires try `ground_model="sommerfeld"`. It supports geometry derivatives and sweeps over fixed frequencies. Use the reflection approximation if frequency is a trainable parameter.

With either solver, import `air_power` from `antsolve.design.diagnostics`. Pass the solution returned by `solver.solve` to `air_power(solution, orders=(24, 48))` to check whether radiation into the air exceeds the available power over soil. Inspect `nonpositive_input` separately and increase the orders if the finer order falls below `minimum_order` or the angular integral still changes appreciably. A deficit can include ground loss.

Use `mesh.subdivide(wire_factor=2, drive_factor=2)` to check a finer mesh. For a larger search, `antsolve.design.optimize_mesh` accepts a starting mesh, frequencies, a stability target and `solve=solver.solve`. Inspect `study.met` and `study.unresolved` before using `study.mesh`. Check the final design on different cuts and verify the derivatives with small changes in geometry.

The source distribution includes the CLI guide, the card reference and worked examples of two-wire feed lines, matching, array phasing and Yagi optimization.

Antsolve’s code is licensed under Apache-2.0. Both packages include `LICENSE` and `NOTICE`. If you publish results, please cite the version you used. The source archive includes `CITATION.cff`.
