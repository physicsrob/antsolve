# Antsolve

Antsolve is a free, open-source successor to NEC-2 that can **work
backwards from a design goal to a cut list**.

Run a NEC-2 deck from your antenna editor or describe the antenna in
Python. Both use the [default solver](docs/solver-interface.md). In a
Python wire design, one PyTorch backward pass gives the sensitivity of
your goal to all the dimensions you vary. Use **compatibility mode**
for the historical NEC-2 calculation and report.

[Install](#install-and-run-the-optimizer) · [Run a deck](#run-an-existing-model) · [Model an installation](#model-an-installation) · [Compare with measurements](docs/Antsolve-antenna-accuracy.pdf)

## Suppress the rear lobes of a 14-element Yagi

[DK7ZB’s 70 cm Yagi](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm) already has a **1.07:1 SWR at 435 MHz** in our free-space model. Can we improve rear rejection across 430–440 MHz on the same 3 m boom?

PyTorch adjusted 14 lengths and 12 positions to suppress the strongest lobe anywhere in the rear half of the horizontal pattern. The optimizer saw just three frequencies, 430, 435 and 440 MHz.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/rejection-narrow.svg">
  <img src="docs/figures/rejection.svg" alt="Antsolve predicts that the lowest front-to-rear ratio across 430–440 MHz rises from 19.7 to 29.0 dB. At 440 MHz the forward lobes nearly coincide and the redesigned Yagi’s rear lobes are smaller.">
</picture>
</p>

We rounded the [cut list](docs/yagi.md#cut-list) to whole millimetres, changed the mesh and checked 41 frequencies. Antsolve predicts a minimum front-to-rear ratio of **29.0 dB**, up from **19.7 dB**. Independent runs in **Fortran NEC-2** put the improvement at **18.9 to 25.8 dB**. Both predict at least 16.2 dBi of forward realized gain and less than 1.45:1 SWR for the redesign.

**How much did gradients help?** We timed two searches to 25 dB with the same gain and SWR limits. PyTorch’s L-BFGS took **12 trials in 23.5 seconds**. Derivative-free COBYQA took **206 trials in 126.9 seconds**. [Compare five runs on one CPU core](docs/yagi.md#what-gradients-bought-us).

Gradients also tell you where to spend time in the workshop. On a
[related 14-element design](docs/tolerances.md), they singled out the
first two directors. Tightening just those cuts from ±1 to ±0.5 mm
gave a predicted **50%** reduction in SWR variance. Fortran simulations
of 256 builds gave **49%**.

## Install and run the optimizer

From the source directory with Python 3.10 or newer, run

```sh
python -m pip install .
python examples/yagi_rejection.py
```

The [example](examples/yagi_rejection.py) places a voltage source across the 12 mm gap. To see which rods matter most for forward gain, differentiate the starting design with respect to all 14 lengths.

```python
from antsolve.design import solve
from examples.yagi_rejection import POSITION_MM, LENGTH_MM, TARGET_MHZ, mesh, yagi

lengths = LENGTH_MM.clone().requires_grad_()
rods, feed = yagi(POSITION_MM, lengths)
antenna = solve(rods, feed, mesh=mesh(19), frequency_hz=TARGET_MHZ * 1e6)
gain = antenna.gain(azimuth_deg=0, elevation_deg=0)
(10 * gain.log10()).mean().backward()
print(lengths.grad)  # Mean forward gain in dBi, differentiated per millimetre.
```

`gain` uses the power accepted by the antenna. The optimizer also
accounts for mismatch to 50 Ω when it checks [realized gain](docs/yagi.md).

## Run an existing model

Export a [plain NEC-2 file](docs/cli.md#use-a-model-from-an-antenna-editor) from your GUI, or try the [redesign](examples/yagi-default.nec).

```sh
cd examples
antsolve yagi-default.nec -o yagi.out
```

For a second listing with NEC-2, run
`antsolve --compat yagi-default.nec -o yagi-nec2.out`.
On the original Yagi and the redesign, compatibility mode matched [all 29,602 pattern rows and 82
feed rows](docs/validation.md#a-complete-report-comparison) from Fortran
NEC2DX. It passed [104 of 105 and 80 of 82 programs](docs/qualification.md)
in two public development sets.

For a smaller first calculation, try the [quarter-wave vertical and
Python dipole](docs/worked-examples.md). The [deck API](docs/backend.md)
returns unrounded currents, fields and file contents.

## Model an installation

Which side of the feedpoint should take the mast? On a
[three-element beam](docs/installations.md#a-three-element-yagi-on-a-mast),
the answer flips when another 100 mm of mast sticks above the boom.
[Choose the cuts with the supports in place](docs/installed-yagi.md)
and check them against construction errors.
The [trimming example](examples/trim_installed.py) searches with wire
rods beside a round boom and mast, then repeats the check on the same
drawing with every conductor meshed as a round surface.

You can also [route ladder line past a pipe](docs/installations.md#ladder-line-beside-a-pipe)
or [bend a coax shield under a metal roof](docs/roof-coax.md).
In the roof example, two equal lengths of coax give a **1.61 dB**
difference in predicted gain toward the same station.

## Why change the solver?

Double the segment count on a [doublet fed with ladder line](examples/README.md#routed-doublet).
The predicted impedance moves **41 Ω with NEC-2** and **0.09 Ω with
Antsolve**. On a lossless doublet, NEC-2 can report 100% efficiency
while its own pattern radiates 1.62 watts per watt accepted.

Antsolve integrates the field equation along the wire and resolves
current near bends and open ends. [How the solver works](docs/how-it-works.md)
follows the doublet from the feed to the far field. You can
[check the power yourself](docs/diagnostics.md#integrate-a-deck-pattern)
or [add insulation and a nearby wall](docs/insulated-doublet.md).

## How close are the predictions to measurements?

Across six NBS Yagis, NEC-2, OpenNEC and Antsolve all came within
0.3 dB of measured forward gain on average. OpenNEC came closest on
an insulated dipole. Antsolve cut the mean admittance error by about
two thirds for a monopole on a metal box.

[Read the antenna validation report (PDF, 27 pages)](docs/Antsolve-antenna-accuracy.pdf)
for the setup, models and measurements from all 19 experiments, or
browse the [comparison and limits](docs/accuracy.md).

## Status and limits

This checkout is **0.5.0rc1**, a release candidate under evaluation.
It has not been released. **0.4.0rc1** is the previous release candidate.
Antsolve runs locally on the CPU.
The [three-dimensional surface models](docs/assemblies.md)
need a C++17 compiler. Check [card coverage](docs/cards.md) before
importing a deck and [numerical warnings](docs/diagnostics.md#where-to-check-a-result)
before relying on a result.

## License and credit

Antsolve’s code is available under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for attribution. Third-party antenna designs and measurement data retain their own terms.

If you build an application with Antsolve, we’d appreciate a credit in your documentation or About screen. If you publish simulation results, please [cite the version you used](CITATION.cff). Both are voluntary.

Antsolve is not affiliated with Lawrence Livermore National Laboratory (LLNL).

[Python guide](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Validation](docs/validation.md) · [Release notes](CHANGELOG.md)
