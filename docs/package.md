# NEC-Neo

Run NEC-2 decks, build physical wire antennas and differentiate their response with PyTorch. Both solvers use NumPy and PyTorch in double precision on the CPU. Install the supplied wheel or run `python -m pip install .` in the source directory. No separate NEC executable is required.

| Solver | Calculation |
| --- | --- |
| `NEC2()`, the default | Historical NEC-2 with the input segmentation and native saved systems |
| `Galerkin()` | Experimental integrated testing of the wire equation with its own saved factors |

Use `solver.simulate` for a deck, `solver.execute` for a parsed program, `solver.read_green` for a saved system and `solver.solve` for a differentiable wire design. Both methods support the same measurements. Use the same method and the same internal cuts to save and resume a job.

## Run a dipole

This example uses a 0.5 m centre-fed wire in free space. The frequency is in MHz and the source voltage is 1 V.

```python
from necneo import Galerkin, simulate

run = simulate("""CE Centre-fed dipole
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1 0
RP 0 181 1 1000 0 0 1 0
EN
""")
result, = run.results
impedance, = result.impedances
print(impedance)

other, = Galerkin().execute(run.program)
print(other.impedances[0])
```

Expect approximately 84.8163 + j48.0086 Ω from NEC-2 and 84.8731 + j48.9078 Ω from Galerkin. Use `run.listing` for the text report and `run.artifacts` for requested file contents. Both are produced on first access. Python calls leave the filesystem unchanged.

`run.solver` and `result.solver` identify the calculation as `"nec2"`. The historical calculation uses the original segments, so `run.subdivisions` is one. Changing the listing layout leaves those choices unchanged.

Run `nec-neo --version` to check the installation. Run `nec-neo --solver galerkin antenna.nec -o integrated.out` to try the experimental calculation. For jobs requesting side files, use an empty directory and `--artifact-dir`. The command refuses to replace existing files.

The default dialect uses free fields. For January 1981 fixed columns, pass the exact deck bytes with `dialect="fixed-bz"`. To write a listing from an existing file, use `python -m necneo antenna.nec -o antenna.out` with a new output name.

## How does resistance change with dipole length?

Use `necneo.design` for round wires with one voltage span, optional series components and a choice of free space, perfect ground or homogeneous soil. Coordinates and radii are in metres. Frequency is in Hz. Reuse the same `Point` at a connection. Here we fix the terminals 0.50/21 m apart so the straight voltage span matches segment 11 of the deck.

```python
import torch
from necneo import Galerkin
from necneo.design import Point, Voltage, mesh_for, solve, wire

def dipole(length_m):
    gap_m = 0.50 / 21
    minus = Point(0, 0, -gap_m / 2)
    plus = Point(0, 0, gap_m / 2)
    wires = {
        "lower": wire(Point(0, 0, -length_m / 2), minus, radius=0.001),
        "upper": wire(plus, Point(0, 0, length_m / 2), radius=0.001),
    }
    return wires, Voltage(minus, plus, peak_v=1)

mesh = mesh_for(*dipole(0.50), counts={"lower": (10,), "upper": (10,)})
length = torch.tensor(0.50, dtype=torch.float64, requires_grad=True)
solution = solve(*dipole(length), mesh=mesh, frequency_hz=[299_792_458, 310e6])
z = solution.impedance_ohm
rE_theta, rE_phi = solution.far_field(azimuth_deg=0, elevation_deg=[0, 30])
slope, = torch.autograd.grad(z[0].real, length)
print(f"Z = {z[0].item():.4f} ohm, dR/dL = {slope.item():.2f} ohm/m")

integrated = Galerkin().solve(*dipole(length), mesh=mesh, frequency_hz=299_792_458)
other_slope, = torch.autograd.grad(integrated.impedance_ohm.real, length)
print(f"Galerkin dR/dL = {other_slope.item():.2f} ohm/m")
```

At 299.792458 MHz the impedance matches the deck. Both `solution.solver` and `run.solver` report `"nec2"`. The local derivative of resistance with respect to tip-to-tip length is **535.38 Ω/m** with NEC-2 and **543.65 Ω/m** with Galerkin. The two complex arrays hold distance times electric field in volts, indexed by frequency then elevation. Azimuth runs from +x toward +y and elevation is measured from the horizon.

For another length, rebuild the points with `dipole(new_length)` and solve again with the same `mesh`. The ten segments on each arm stretch with the wire while the single driven segment stays fixed. Check sensitivity to the cuts before relying on a derivative.

To check the cuts at a fixed length, `mesh.subdivide(wire_factor=2)` doubles the ordinary counts and leaves the drive alone. Set `drive_factor=2` as well to double both. The new mesh has `segment_count == 42` in that case. Solve again and call `necneo.design.diagnostics.mesh_change` on the two solutions at your chosen directions. It reports signed changes in impedance, feed current, accepted power, complex fields and, for positive accepted power, linear gain. The solver never refines a supplied mesh.

For a larger search, `necneo.design.optimize_mesh` takes a starting mesh, frequencies and a stability target. Pass `solve=method.solve` to choose the calculation. Inspect `study.met` and `study.unresolved` before reusing `study.mesh`. The study runs in inference mode. Rebuild the design from live parameters for gradients and check the tuned antenna on a different mesh.

## Limits

The deck interpreter handles a documented subset of NEC-2, including wire, surface and mixed programs. Numerical and formatting conventions vary by input profile. Unsupported programs may raise `necneo.Unsupported`. Internal subdivisions change the calculation. Native saved files require the unrefined historical method. A Galerkin result can differ from the historical solution even when both use the same mesh.

The design API requires a fixed connection graph and one voltage source. Geometry and frequency derivatives are local to the mesh and the numerical branches used. Check them with finite differences before relying on an optimizer. For free space or perfect ground, `necneo.design.diagnostics.power_balance` checks radiated power plus load loss against accepted power. Mesh stability, energy balance and agreement with historical reports each answer a different question.

The source archive includes a step-by-step README, technical guides and six runnable antenna examples.
