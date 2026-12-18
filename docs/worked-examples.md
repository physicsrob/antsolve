# A quarter-wave vertical and a dipole over soil

Choose either example. The first starts with an existing NEC-2 file. The second starts with a physical design in Python. Both run from the source directory after [installation](../README.md#install-and-run-the-optimizer).

## Read a NEC-2 report and its numerical results

In [`vertical.nec`](../examples/vertical.nec), `GW` describes a 49 cm vertical wire and `GN` places it over a perfect ground plane. `FR` selects three frequencies starting at 144 MHz, `EX` drives the base and `RP` requests a radiation pattern.

```text
CE Quarter-wave vertical over perfect ground
GW 1 15 0 0 0 0 0 0.49 0.003
GE 1
GN 1
FR 0 3 0 0 144 2
EX 0 1 1 0 1
RP 0 91 1 1000 0 0 1 0
EN
```

From the source directory, write a standard NEC-2 listing or try the experimental solver on the same input. Choose a new file name for each report.

```sh
nec-neo examples/vertical.nec -o vertical.out
nec-neo --solver galerkin examples/vertical.nec -o comparison.out
```

For a script, read the file once and use the unrounded results directly.

```python
from pathlib import Path
from necneo import NEC2

deck = Path("examples/vertical.nec").read_bytes()
run = NEC2().simulate(deck)
for result in run.results:
    z = result.impedances[0]
    print(f"{result.frequency_mhz:.0f} MHz   {z.real:.1f} {z.imag:+.1f}j Ω")
```

```text
144 MHz   35.8 -0.5j Ω
146 MHz   37.4 +5.3j Ω
148 MHz   39.0 +11.0j Ω
```

`run.listing` gives you the full text report. `run.artifacts` contains any requested side files. The Python call writes nothing to disk.

### What does compatibility mean?

Use the **default NEC-2 solver and the original segmentation** to reproduce a historical calculation. Free-field input follows NEC2DX. For the original January 1981 fixed columns use `--dialect fixed-bz` or `NEC2().simulate(deck, dialect="fixed-bz")`.

For the vertical above, [598 of 603 lines](validation.md#a-complete-report-comparison) matched NEC2DX exactly, including all 273 rows of the radiation patterns. Only the program banner and four timing lines differed.

See the [card reference](cards.md), [command line](cli.md) and [Python access to NEC-2 results](backend.md). The [validation guide](validation.md#does-it-reproduce-nec-2) covers the broader compatibility tests.

## Raise a dipole over soil

![Radiation patterns of the same horizontal dipole at two heights above soil. Raising the wire from 6 m to 12 m increases gain at 15 degrees elevation from 0.2 to 6.3 dBi.](figures/dipole.svg)

*One dipole, two heights, equal accepted power. The wireframes show field strength at 14.2 MHz on a common scale. The white dots mark 15° elevation, broadside to the wire.*

**Is it worth raising a dipole from 6 m to 12 m on the 20-metre band?** In the Galerkin calculation shown above, the higher wire gains **6.1 dB** at 15° above the horizon and loses **11.7 dB** at 60°.

Define the antenna once as a function of height. The tips stay 10 m apart, the feed terminals stay 5 cm apart and both arms move together. `mesh_for` divides the wire into segments once, so the two calculations use the same cuts. Distances are in metres and frequency is in Hz.

```python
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
```

The wire runs along the x-axis, so 90° azimuth looks broadside. The two heights give **0.2 dBi** and **6.3 dBi** at 15° elevation. Change `15` to `60` to see the tradeoff. The model includes reflection from homogeneous soil. It omits the mast, feed line and mismatch losses.

### How much would another metre buy?

The result is a PyTorch tensor. Continue the example to differentiate gain with respect to height.

```python
import torch

h = torch.tensor(12.0, dtype=torch.float64, requires_grad=True)
slope, = torch.autograd.grad(gain_dbi(h, 15), h)
print(f"{slope.item():+.2f} dB per metre")
```

At 12 m the local slope is **+0.58 dB per metre**. Raising the wire a full metre gives **+0.44 dB**, which you can check with `gain_dbi(13, 15) - gain_dbi(12, 15)`. The slope changes as the pattern moves.

### How much does the mesh matter?

Import `NEC2` and set `solver = NEC2()`. Both solvers predict a 6.1 dB improvement at 15°, but look at the absolute gain for the higher antenna.

| `max_length_m` | Segments | NEC-2 | Galerkin |
| --- | ---: | ---: | ---: |
| `0.25` | 41 | 7.1 dBi | 6.3 dBi |
| `0.05` | 201 | 6.3 dBi | 6.3 dBi |

The finer mesh brings the two predictions together. [Choose a mesh](meshing.md) before optimizing, keep it fixed during the search and check the final design on different cuts.

For a full optimization, the [Yagi example](../examples/README.md#yagi-optimization) adjusts three element lengths and two spacings with PyTorch.

## Choose the solver

You can use either solver with either API. Both use the method of moments to find the currents that produce the radiated field. They differ in how they enforce the field equation along a wire.

**`NEC2()` is the default.** It reproduces the historical NEC-2 calculation, testing the equation at the centre of each wire segment. Choose it to reproduce an existing model or compare a new design with a published NEC-2 result.

**`Galerkin()` is experimental.** It tests the equation by integrating along the wire. This can make the answer less sensitive to exactly where the segments meet. On a [doublet with a two-wire feed line](../examples/README.md#routed-doublet), doubling the number of segments changed the predicted input impedance by 41 Ω with NEC-2 and 1.2 Ω with Galerkin. A stable prediction still needs [checking against measurements](validation.md#how-close-is-the-prediction-to-a-real-antenna).

[More examples](../examples/README.md) · [Wire design in Python](design.md) · [Solver guide](solver-interface.md)
