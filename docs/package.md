# NEC-Neo

NEC-Neo is an antenna simulation engine for Python. Compute feedpoint impedance, wire and surface currents, near fields and radiation patterns on the CPU with NumPy and PyTorch. Calculations use double precision. No separate NEC executable is required.

Choose either of two independent interfaces.

* **NEC-2 files.** Run a `.nec` file from the command line or read it into Python. Use the familiar text report or work directly with the numbers.
* **Python designs.** Build a wire antenna from points, conductors and a voltage source. Differentiate a measurement with respect to a dimension using PyTorch.

**`NEC2()` is the default for both interfaces.** It tests the field equation at the centre of each wire segment. The experimental **`Galerkin()`** solver integrates the equation along each wire. It evaluates boundary terms analytically and concentrates numerical integration near close conductors. Switch solvers without changing the geometry or measurement code.

Choose `Galerkin()` in Python or `--solver galerkin` on the command line. Both report `galerkin`. Check mesh sensitivity, especially at bends and feeds. A two-wire feeder can balance total power and still show unexplained power flowing out of a passive bend.

When restarting a Galerkin calculation, use the same subdivisions. Version 3 saves from the analytical preview remain readable. Rerun `WG` for older Galerkin saves. Both NEC-2 formats are unchanged.

## Run a NEC-2 file

A NEC-2 program is a sequence of instructions called cards. Here a vertical wire (`GW`) stands on perfect ground (`GN`). The program drives its base (`EX`) and requests a pattern (`RP`) at three frequencies (`FR`).

```python
from necneo import NEC2

deck = """CE Quarter-wave vertical over perfect ground
GW 1 15 0 0 0 0 0 0.49 0.003
GE 1
GN 1
FR 0 3 0 0 144 2
EX 0 1 1 0 1
RP 0 91 1 1000 0 0 1 0
EN
"""
run = NEC2().simulate(deck)
for result in run.results:
    z = result.impedances[0]
    print(f"{result.frequency_mhz:.0f} MHz   {z.real:.1f} {z.imag:+.1f}j ohm")
```

At 146 MHz the predicted input impedance is **37.4 + j5.3 Ω**. Use `run.listing` for the report and `run.artifacts` for the requested files. The Python call writes nothing to disk. To run an existing file, pass its contents to `simulate` as text or bytes.

From the command line, use a new name for each report. The runner refuses to overwrite existing files.

```sh
nec-neo antenna.nec -o antenna.out
nec-neo --solver galerkin antenna.nec -o comparison.out
```

Historical reproduction uses the default solver with the original segment cuts. The default free-field dialect follows NEC2DX. For January 1981 fixed columns, supply the original bytes with `dialect="fixed-bz"` or use `--dialect fixed-bz`. The interpreter supports a subset of wire, surface and mixed programs. Unsupported combinations can raise `necneo.Unsupported`. Report banners, timings and final digits can differ from the historical programs.

## Design a wire antenna in Python

What happens to low-angle gain if you raise a horizontal dipole on the 20-metre band? Define the height as a parameter and hold the wire lengths, feed and mesh fixed. Distances are in metres and frequency is in Hz.

```python
import torch
from necneo import Galerkin
from necneo.design import Point, Soil, Voltage, mesh_for, wire

def dipole(height):
    a, b = Point(-0.025, 0, height), Point(0.025, 0, height)
    wires = {
        "left": wire(Point(-5, 0, height), a, radius=0.001),
        "right": wire(b, Point(5, 0, height), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

solver = Galerkin()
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

The Python design interface covers round wires, one voltage source, series components, free space, perfect ground and homogeneous soil. Reuse a `Point` wherever two conductors join. Differentiate with a fixed connection graph and mesh. To check the same design with NEC-2, import `NEC2` and replace `solver = Galerkin()` with `solver = NEC2()`.

Use `mesh.subdivide(wire_factor=2, drive_factor=2)` to check a finer mesh. For a larger search, `necneo.design.optimize_mesh` accepts a starting mesh, frequencies, a stability target and `solve=solver.solve`. Inspect `study.met` and `study.unresolved` before using `study.mesh`. Check the final design on different cuts and verify the derivatives with small changes in geometry.

The source distribution includes the CLI guide, the card reference and worked examples of two-wire feed lines, matching, array phasing and Yagi optimization.
