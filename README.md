# NEC-Neo

**Antenna simulation and design in Python, with a choice of two solvers and gradients from PyTorch.**

How much wire would you trim from a half-metre dipole to bring it to resonance at 299.792458 MHz? NEC-Neo can read the original NEC-2 deck, calculate the feed impedance, and tell you how fast the reactance changes as you shorten the arms. Three steps of an optimizer get you to about **13 mm off each end**.

![A simulated half-metre dipole starts with 49 ohms of inductive reactance. Shortening it to 474 mm brings the reactance to zero.](docs/figures/dipole.svg)

[Run a deck](#run-a-deck) · [Tune a dipole](#tune-a-dipole) · [Model a feed line](#model-the-feed-line) · [Examples](examples/README.md) · [Compatibility](#how-far-does-compatibility-go)

## Install

From a local checkout with Python 3.10 or newer, run

```sh
python -m pip install .
```

The backend uses NumPy and PyTorch on the CPU, with double precision throughout. The NEC-2 and Galerkin solvers ship together. Neither requires a separate NEC executable, a compiler or a GPU.

## Run a deck

This is a 1 mm radius wire in free space, driven by one volt at the center. Frequencies on NEC cards are in MHz.

```python
from necneo import simulate

run = simulate("""CE Half-metre dipole
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1
RP 0 181 1 1000 0 0 1 0
EN
""")

result, = run.results
print(result.impedances[0])                         # 84.816 + 48.009j Ω
print(result.observations[0].pattern.total_db.max())  # 2.18 dBi
```

Use the unrounded numbers in your own calculations. Use `run.listing` for the NEC-2 report and `run.artifacts` for the requested files. The Python call writes nothing to disk.

Already have a deck? The file runner accepts free fields and the original fixed columns. Choose a new output name for each report.

```sh
nec-neo benchmarks/models/half.nec -o half.out
nec-neo --dialect fixed-bz benchmarks/fixed/half.nec -o half-1981.out
nec-neo --solver galerkin benchmarks/models/half.nec -o integrated.out
```

## Tune a dipole

Keep the drive width fixed and let the two arms shorten equally. Use metres for geometry and Hz for frequency. The example asks PyTorch for the slope of the input reactance, then uses that slope to choose the next length.

```python
import torch
from necneo import Galerkin
from necneo.design import Point, Voltage, mesh_for, wire

def dipole(length):
    a = Point(0, 0, -0.25 / 21)
    b = Point(0, 0,  0.25 / 21)
    wires = {
        "lower": wire(Point(0, 0, -length / 2), a, radius=0.001),
        "upper": wire(b, Point(0, 0, length / 2), radius=0.001),
    }
    return wires, Voltage(minus=a, plus=b)

solver = Galerkin()
mesh = mesh_for(*dipole(0.50), counts={"lower": (10,), "upper": (10,)})

def reactance(length, cuts):
    antenna = solver.solve(*dipole(length), mesh=cuts, frequency_hz=299_792_458)
    return antenna.impedance_ohm.imag

length = torch.tensor(0.50, dtype=torch.float64)
for _ in range(3):
    length.requires_grad_()
    x = reactance(length, mesh)
    slope, = torch.autograd.grad(x, length)
    length = (length - x / slope).detach()

print(f"{length.item() * 1000:.2f} mm")
```

**Check the answer on a different mesh.** Keep those dimensions and double the number of pieces in the arms and the drive. For the example above, run `reactance(length, mesh.subdivide(wire_factor=2, drive_factor=2))`.

| Solver | Resonant length on 21 segments | Reactance at that length on 42 segments |
| --- | ---: | ---: |
| `NEC2()` | 474.44 mm | +1.16 Ω |
| `Galerkin()` | 474.01 mm | +0.73 Ω |

The optimizer found a zero on the mesh it was given. The last column tells you how much that answer moved. [Select a mesh](docs/meshing.md) separately, keep it fixed during optimization and check the final antenna again. [Power balance](docs/design.md#check-the-numerical-result-separately) provides a second check in free space or above a perfect conductor.

## Model the feed line

Where should the voltage source go if you want to know what the tuner sees? Put it at the shack. Follow each conductor of the line up to its own antenna terminal. The pair can radiate and carry common-mode current.

```python
from necneo import NEC2
from necneo.design import Point, Soil, Voltage, wire

a, b = Point(3, -0.05, 2), Point(3, 0.05, 2)
left, right = Point(0, -0.05, 15), Point(0, 0.05, 15)
wires = {
    "line_a": wire(a, left, radius=0.001),
    "line_b": wire(b, right, radius=0.001),
    "left": wire(left, Point(-10, -0.05, 15), radius=0.001),
    "right": wire(right, Point(10, 0.05, 15), radius=0.001),
}
station = NEC2().solve(
    wires, Voltage(minus=a, plus=b),
    ground=Soil(epsilon_r=13, conductivity_s_per_m=0.005),
    frequency_hz=[7.1e6, 14.2e6, 28.4e6], max_length_m=0.5,
)
print(station.impedance_ohm)
```

Share a `Point` to make an electrical joint. Share a dimension to move two wires together. The [routed doublet](docs/design.md#what-impedance-will-the-tuner-see) adds a bend to each conductor and differentiates gain with respect to the line's position. Closely spaced wires are particularly sensitive to the mesh.

## Choose the calculation

Both solvers offer `simulate`, `execute`, `read_green` and `solve`. Changing the method leaves the antenna, measurement code and units alone.

| | Use it for |
| --- | --- |
| **NEC-2** · default | Reproducing historical NEC-2 calculations, listings and native numerical Green's function files. |
| **Galerkin** · experimental | Testing the wire equation over each interval and studying sensitivity to the mesh. It uses its own saved factors. |

[Decks](docs/backend.md) can include wire and surface models, multiple drives, networks, ground, near fields, patterns and restarts. The [differentiable API](docs/design.md) covers round wires, one voltage span, series components, and free space, perfect ground or homogeneous soil. Both paths report which solver ran.

## How far does compatibility go?

Both solvers complete [87 reference programs](experiments/solvers/coverage.md) covering all 35 supported card names. The historical path is checked separately against two Fortran implementations. All ten manual examples run in both input profiles.

We still have [three known exceptions](compatibility/acceptance/check.md#accepted-development-exceptions) in the public development sets. The [99% target on unseen programs](docs/qualification.md) remains open. Agreement with NEC-2 tells you how faithfully a program was reproduced. Confidence in a physical prediction also takes mesh checks and [independent measurements](benchmarks/nbs/README.md).

[Card reference](docs/cards.md) · [Solver guide](docs/solver-interface.md) · [Architecture](ARCHITECTURE.md) · [Validation](docs/validation.md) · [Research archive](docs/research-index.md) · [Release notes](CHANGELOG.md)
