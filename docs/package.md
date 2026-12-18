# NEC-Neo antenna simulation backend

NEC-Neo runs a subset of NEC-2 wire, surface and mixed antenna programs, returning unrounded results and NEC-2 listings. You can also build wire antennas in Python and differentiate their response. This development build uses PyTorch and NumPy in double precision on the CPU.

## Run a dipole

This example uses a 0.5 m centre-fed wire in free space. The frequency is in MHz and the source voltage is 1 V.

```python
from necneo import simulate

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
```

Expect approximately 84.8163 + j48.0086 Ω. Use `run.listing` for the text report and `run.artifacts` for requested file contents. Both are produced on first access. Python calls leave the filesystem unchanged.

`run.solver` and `result.solver` identify the calculation as `"nec2"`. The historical calculation uses the original segments, so `run.subdivisions` is one. Changing the listing layout leaves those choices unchanged.

The default dialect uses free fields. For January 1981 fixed columns, pass the exact deck bytes with `dialect="fixed-bz"`. To write a listing from an existing file, use `python -m necneo antenna.nec -o antenna.out` with a new output name.

## How does resistance change with dipole length?

Use `necneo.design` for unloaded, perfectly conducting wires with one voltage source in free space or above homogeneous soil. Coordinates and radii are in metres. Reuse the same `Point` at a connection. Here we fix the terminals 0.50/21 m apart so the straight voltage span matches segment 11 of the deck.

```python
import torch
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
```

At 299.792458 MHz the impedance matches the deck. Both `solution.solver` and `run.solver` report `"nec2"`. The local derivative of resistance with respect to tip-to-tip length is **535.38 Ω/m**. The two complex arrays hold distance times electric field in volts, indexed by frequency then elevation. Azimuth runs from +x toward +y and elevation is measured from the horizon.

For another length, rebuild the points with `dipole(new_length)` and solve again with the same `mesh`. The ten segments on each arm stretch with the wire while the single driven segment stays fixed. Check sensitivity to the cuts before relying on a derivative.

To check the cuts at a fixed length, `mesh.subdivide(wire_factor=2)` doubles the ordinary counts and leaves the drive alone. Set `drive_factor=2` as well to double both. The new mesh has `segment_count == 42` in that case. Solve again and call `necneo.design.diagnostics.mesh_change` on the two solutions at your chosen directions. It reports signed changes in impedance, feed current, accepted power, complex fields and, for positive accepted power, linear gain. The solver never refines a supplied mesh.
