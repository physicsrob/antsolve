# Antsolve

Antsolve is a free, open-source antenna simulator that can **work backwards from a design goal to a cut list**.
In [Python](#redesign-the-yagi-in-python), PyTorch gradients guide each adjustment. The same [default solver](docs/solver-interface.md) also lets you [run an existing NEC-2 deck](#run-an-existing-model) on your CPU.

## Suppress the rear lobes of a 14-element Yagi

**Antsolve predicts 9.2 dB better rear rejection for a 70 cm Yagi redesigned in Python. Independent [Fortran NEC-2 simulations](docs/validation.md#a-complete-report-comparison) predict a 6.9 dB improvement.**

We started with [Martin Steyer’s published 14-element Yagi (DK7ZB)](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm). A deep null straight back can hide a strong lobe off to one side. We compared forward gain at 0° with the strongest response sampled from 90° through 270° in the horizontal plane.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/rejection-narrow.svg">
  <img src="docs/figures/rejection.svg" alt="Antsolve predicts that the lowest front-to-rear ratio across 430–440 MHz rises from 19.7 to 29.0 dB. At 440 MHz the forward lobes nearly coincide and the redesigned Yagi’s rear lobes are smaller.">
</picture>
</p>

PyTorch adjusted 14 lengths and 12 positions on the same 3 m boom using only **430, 435 and 440 MHz**. We rounded the [cut list](docs/yagi.md#cut-list) to whole millimetres and checked both designs on a finer mesh at **41 frequencies across 430–440 MHz**.

- **Antsolve** predicts a rise in minimum front-to-rear ratio from **19.73 to 28.96 dB**.
- **Fortran NEC-2** predicts a rise from **18.93 to 25.79 dB** using the same [original](examples/yagi-dk7zb.nec) and [redesigned](examples/yagi-default.nec) decks.

Both predict at least 16.2 dBi of forward realized gain and SWR below 1.45:1 for the redesign. These free-space models omit the boom, mast and feed line. We haven’t measured the redesign.

## Install and run the optimizer

On GitHub, choose **Code → Download ZIP**. Unzip it and open a terminal in the folder containing `pyproject.toml` and `examples/`. You’ll need Python 3.10 or newer. These wire examples need no compiler or external NEC executable.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
```

On Windows, replace the first two lines with `py -m venv .venv` and `.venv\Scripts\activate`.

Run `antsolve examples/vertical.nec -o vertical.out`. The `-o` option requires hard links. Omit `-o vertical.out` to print the report in the terminal. Look under **ANTENNA INPUT PARAMETERS** for **37.4 + j5.2 Ω** at 146 MHz. This [quarter-wave vertical](docs/worked-examples.md) touches perfect ground. The Python design API requires wires to clear the plane.

### Redesign the Yagi in Python

Start `python` in the same directory and paste this example. One PyTorch backward pass tells you how the original Yagi’s mean forward gain changes per millimetre for each of the 14 rods.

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

This gain uses accepted power. The optimizer includes mismatch to 50 Ω in [realized gain](docs/yagi.md).

Type `exit()` to return to your terminal. Run the full search and allow a few minutes for the cut list and 41-frequency check.

```sh
python examples/yagi_rejection.py
```

```text
Design       Min front/rear    Min realized gain    Max SWR (50 ohms)
DK7ZB             19.73 dB            16.11 dBi          1.72:1
Redesign          28.96 dB            16.28 dBi          1.39:1
```

For nearby frequencies, adjust `TARGET_MHZ` in the [script](examples/yagi_rejection.py). The search limits length changes to 20 mm and keeps the end positions fixed. For another band, start with element lengths (`LENGTH_MM`) and spacing (`POSITION_MM`) sized for that band. The final check uses 41 evenly spaced frequencies from the lowest to the highest target.

### How much did gradients help?

We timed each search until a trial reached at least 25 dB rear rejection, at least 16 dBi forward realized gain and at most 1.5:1 SWR at all three design frequencies.

- **L-BFGS with gradients** took **12 trials in 23.5 seconds**.
- **Derivative-free COBYQA** took **206 trials in 126.9 seconds**.

These [medians from five runs on one CPU core](docs/yagi.md#what-gradients-bought-us) come from [yagi_default.json](examples/data/yagi_default.json). The optimizer smooths the worst rear response and penalizes gain below 16.45 dBi and SWR above 1.28:1. The table above gives the sampled extremes from the separate 41-frequency check.

On a [separate Yagi design](docs/tolerances.md), gradients predicted that tightening the first two director cuts from ±1 to ±0.5 mm would reduce summed SWR variance across three frequencies by **50%**. Fortran simulations of 256 builds gave **49%**.

## Run an existing model

After [installation](#install-and-run-the-optimizer), export a [plain NEC-2 deck](docs/cli.md#use-a-model-from-an-antenna-editor) from your editor or run the redesign from the source directory.

```sh
cd examples
antsolve yagi-default.nec -o yagi.out
```

For the historical NEC-2 calculation and report, stay in `examples`, keep the original segmentation and run `antsolve --compat yagi-default.nec -o yagi-nec2.out`. After running the Yagi CLI examples you need, use `cd ..` to return to the project root.

Compatibility mode matched [all 29,602 pattern rows and 82 feed rows](docs/validation.md#a-complete-report-comparison) from Fortran NEC2DX across both Yagis. It passed [104 of 105 and 80 of 82 programs](docs/qualification.md) in two public development sets. The [Python deck API](docs/backend.md) returns unrounded currents and fields.

## Model an installation

At 440 MHz, adding a mast to the [14-rod Yagi redesign](docs/yagi.md#rear-rejection-with-an-offset-mast) raises predicted SWR on 50 Ω only from 1.13 to 1.20, yet rear rejection drops by **7.4 dB**. [Optimize with the supports in place](docs/installed-yagi.md). Under a [metal roof](docs/roof-coax.md), rerouting the same coax changes predicted gain toward one station by **1.61 dB**.

These [surface models](docs/assemblies.md) require a C++17 compiler on Linux or macOS and don’t run on native Windows.

## How reliable are the predictions?

**Segmentation.** Doubling the segment count on a [ladder-line doublet](examples/README.md#routed-doublet) shifts predicted impedance by 41 Ω with NEC-2 and 0.09 Ω with Antsolve. [How the solver works](docs/how-it-works.md) explains how Antsolve resolves current near bends and wire ends.

**Measurements.** Across six NBS Yagis, NEC-2, OpenNEC and Antsolve all came within 0.3 dB of measured forward gain on average. OpenNEC came closest on an insulated dipole. Antsolve cut mean admittance error by about two thirds on a monopole on a metal box. See [all 19 experiments (PDF)](docs/Antsolve-antenna-accuracy.pdf) and [limits](docs/accuracy.md).

## Status and license

Release candidate **0.5.0rc2** is still under evaluation and hasn’t been released. Check [card coverage](docs/cards.md) and [numerical warnings](docs/diagnostics.md#where-to-check-a-result) before relying on a result.

Antsolve’s code is available under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for attribution. Third-party antenna designs and measurement data retain their own terms. Application credits and [version citations](CITATION.cff) are welcome and voluntary. Antsolve is not affiliated with Lawrence Livermore National Laboratory (LLNL).

[Python guide](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Validation](docs/validation.md) · [Release notes](CHANGELOG.md)
