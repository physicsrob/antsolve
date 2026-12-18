# NEC-Neo

**Antenna simulation with NEC-2 compatibility and PyTorch gradients.**

NEC-Neo calculates feedpoint impedance, currents, near fields and radiation patterns. It has two independent APIs.

* **[NEC-2 compatibility](#the-nec-2-interface)** · Run an existing `.nec` file and get a NEC-2 report. From Python, you can also read the unrounded results as NumPy arrays.
* **[Python design](#the-python-interface)** · Describe the wires, feed and ground in physical units. Make a dimension a PyTorch parameter to see how moving a wire changes the result.

![Radiation patterns of the same horizontal dipole at two heights above soil. Raising the wire from 6 m to 12 m increases gain at 15 degrees elevation from 0.2 to 6.3 dBi.](docs/figures/dipole.svg)

*One dipole, two heights, equal accepted power. The wireframes show field strength at 14.2 MHz on a common scale. The white dots mark 15° elevation, broadside to the wire. [Run the calculation in Python](#the-python-interface).*

## Two solvers

You can use either solver with either API. Both use the method of moments to find the currents that produce the radiated field. They differ in how they enforce the field equation along a wire.

**`NEC2()` is the default.** It reproduces the historical NEC-2 calculation, testing the equation at the centre of each wire segment. Choose it to reproduce an existing model or compare a new design with a published NEC-2 result.

**`Galerkin()` is experimental.** It tests the equation by integrating along the wire. This can make the answer less sensitive to exactly where the segments meet. On a [doublet with a two-wire feed line](examples/README.md#routed-doublet), doubling the number of segments changed the predicted input impedance by 41 Ω with NEC-2 and 1.2 Ω with Galerkin. A stable prediction still needs [checking against measurements](docs/validation.md#how-close-is-the-prediction-to-a-real-antenna).

## Install

With Python 3.10 or newer, run this from a checkout or the unpacked **0.1.0rc1** source archive.

```sh
python -m pip install .
```

Both solvers use NumPy and PyTorch on the CPU in double precision. You can run the [examples](examples/README.md) without a Fortran compiler, a separate NEC executable or a GPU. [Wheel installation and verification](docs/release.md)

## The NEC-2 interface

The **Numerical Electromagnetics Code** is a Fortran antenna simulator. Its second version, NEC-2, gave antenna designers a common format for sharing models. The original program read a *deck* of instructions, one per card. Today each card occupies one line of a `.nec` file. The first two letters identify the instruction.

In [`vertical.nec`](examples/vertical.nec), `GW` describes a 49 cm vertical wire and `GN` places it over a perfect ground plane. `FR` selects three frequencies starting at 144 MHz, `EX` drives the base and `RP` requests a radiation pattern.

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

For the vertical above, [598 of 603 lines](docs/validation.md#a-complete-report-comparison) matched NEC2DX exactly, including all 273 rows of the radiation patterns. Only the program banner and four timing lines differed.

The interpreter recognises [35 card names](docs/cards.md), with [limits on some options and combinations](docs/backend.md#current-scope). We compare execution order, numerical results, report layout and requested files with NEC2DX and the reconstructed January 1981 Fortran program. The numerical checks allow for differences in the last digits.

All ten manual examples run in both formats. The default solver passes **104 of 105** and **80 of 82** programs in two public development sets. The [three exceptions](docs/validation.md#what-still-differs) remain in those counts. The [pass rate on unseen files](docs/qualification.md) is still an open question.

[Card reference](docs/cards.md) · [Command line](docs/cli.md) · [Python access to NEC-2 results](docs/backend.md)

## The Python interface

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

The finer mesh brings the two predictions together. [Choose a mesh](docs/meshing.md) before optimizing, keep it fixed during the search and check the final design on different cuts.

For a complete optimization, the [Yagi example](examples/optimize_yagi.py) adjusts three element lengths and two spacings with PyTorch. On a second mesh, both solvers predict **7.78 dBi** mean forward realized gain across three frequencies. The average improves, [at a cost of about 0.7 dB at 290 MHz](examples/README.md#yagi-optimization).

## More antenna designs

| Question | Example |
| --- | --- |
| What impedance will the tuner see at the end of a two-wire feed line? | [Route both conductors and allow common-mode current](examples/routed_doublet.py) |
| How much inductance will tune a short dipole? | [Choose a coil and account for winding loss](examples/tune_loaded_dipole.py) |
| Can I reverse an array's beam by changing the feed phase? | [Reuse the saved system for a second drive](examples/restart_array.py) |

The [Python design API](docs/design.md) covers round wires, one voltage source, series components and free space, perfect ground or homogeneous soil. The [NEC-2 interface](docs/backend.md) also supports surface patches, networks, multiple sources, incident waves and saved systems.

[All examples](examples/README.md) · [Solver guide](docs/solver-interface.md) · [Validation and measurements](docs/validation.md) · [Architecture](ARCHITECTURE.md) · [Release notes](CHANGELOG.md)

The source archive includes the examples and guides. The [research checkout](docs/research-index.md) also includes the experiments and tests linked from the guides.
