# NEC-Neo

We’re building a free, open-source successor to NEC-2 that can **work backwards from a design goal to a cut list**.

Run your existing decks and get the familiar NEC-2 report. Or design an antenna in Python. Our **differentiable field solver** gives PyTorch the gradient for every length and spacing in one backward pass.

## Suppress the rear lobes of a 14-element Yagi

[DK7ZB’s 70 cm Yagi](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm) already has a **1.09:1 SWR at 435 MHz** in our free-space model. Can we improve rear rejection across 430–440 MHz on the same 3 m boom?

PyTorch adjusted 14 lengths and 12 positions to suppress the strongest lobe in the rear half of the horizontal pattern. It used NEC-Neo’s **default NEC-2 solver** at just 430, 435 and 440 MHz.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/rejection-narrow.svg">
  <img src="docs/figures/rejection.svg" alt="Across 430–440 MHz the lowest front-to-rear ratio rises from 18.9 to 29.1 dB. At 440 MHz the forward lobes nearly coincide and the redesigned Yagi’s rear lobes are smaller.">
</picture>
</p>

We rounded the [cut list](docs/yagi.md#cut-list) to whole millimetres and ran both decks through **Fortran NEC-2** (NEC2DX) at 41 frequencies. The worst front-to-rear ratio rose from **18.9 to 29.1 dB**. Forward realized gain fell 0.3 dB at 430 MHz and rose 0.6 dB at 440 MHz.

NEC-Neo matched [all 29,602 pattern rows and 82 feed impedances](docs/validation.md#a-complete-report-comparison) exactly.

**How much did gradients help?** We timed two searches to 25 dB at the three design frequencies, with the same gain and SWR limits. PyTorch’s L-BFGS took **14 trials in 8.1 seconds**. Derivative-free COBYQA took **142 trials in 24.4 seconds**. [Compare five runs on one CPU core](docs/yagi.md#what-gradients-bought-us).

**Which two cuts matter most for SWR?** Gradients pointed to the first two directors. Tightening those lengths from ±1 to ±0.5 mm gave a predicted **50%** reduction in total SWR variance across the three frequencies. Fortran simulations of 256 builds gave **49%**. [See both cut lists, including one optimized for ±1 mm throughout](docs/tolerances.md).

## Install and run the optimizer

Run these commands from the source directory with Python 3.10 or newer.

```sh
python -m pip install .
python examples/yagi_rejection.py
```

The [script](examples/yagi_rejection.py) starts with the published 4 mm rods. It lengthens each arm of the driven element from 156 to 163 mm and keeps the 12 mm gap.

```python
from necneo import NEC2
from necneo.design import Point, Voltage, wire
from examples.yagi_rejection import POSITION_MM, LENGTH_MM, mesh

x, half = POSITION_MM / 1000, LENGTH_MM / 2000
rods = {}
for i, (p, h) in enumerate(zip(x, half)):
    if i != 1:  # The second element is split at the feed.
        rods[str(i)] = wire(Point(p, 0, -h), Point(p, 0, h), radius=0.002)

a, b = Point(x[1], 0, -0.006), Point(x[1], 0, 0.006)
rods["lower"] = wire(Point(x[1], 0, -half[1]), a, radius=0.002)
rods["upper"] = wire(b, Point(x[1], 0, half[1]), radius=0.002)
feed = Voltage(minus=a, plus=b)
antenna = NEC2().solve(rods, feed, mesh=mesh(19), frequency_hz=[430e6, 435e6, 440e6])
```

## Run an existing model

Export a [plain NEC-2 file](docs/cli.md#use-a-model-from-an-antenna-editor) from your GUI, or try the [published geometry](examples/yagi-dk7zb.nec) and the [redesign](examples/yagi-redesign.nec).

```sh
cd examples
nec-neo yagi-redesign.nec -o yagi.out
```

NEC-Neo passed [104 of 105 and 80 of 82 models](docs/validation.md#does-it-reproduce-nec-2) in two public development sets.

## When segmentation changes the answer

On a [doublet fed with ladder line](examples/README.md#routed-doublet), doubling the segment count changed the predicted input impedance by **41 Ω with NEC-2** and **1.2 Ω with Galerkin**.

NEC-2 tests the field equation at segment centres. Galerkin integrates it along the wire, evaluating boundary terms analytically to resolve the sharp peaks between close conductors. Try `--solver galerkin` on the same deck or [switch solvers in Python](docs/solver-interface.md).

## Status and limits

**0.1.0rc1** runs locally on the CPU. We consulted the NEC-2 Fortran listing and the NEC2++ source. Before public release we need to [review their notices and choose a license](docs/release.md#before-publication).

Galerkin is experimental. On a two-wire feeder, total power balances while a passive bend still appears to emit power. See [validation and open questions](docs/validation.md#beyond-nec-2), [supported cards](docs/cards.md) and [known differences](docs/validation.md#what-still-differs).

NEC-Neo is not affiliated with Lawrence Livermore National Laboratory (LLNL).

[Python guide](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Validation](docs/validation.md) · [Release notes](CHANGELOG.md)
