# NEC-Neo

We’re building a free, open-source successor to NEC-2 that can **work backwards from a design goal to a cut list**.

NEC-Neo runs your existing decks and writes the familiar NEC-2 report. For new designs, describe the antenna in Python. The field solver is **differentiable**, so PyTorch can optimize element lengths and spacings together.

## The boom is already drilled

This 70 cm Yagi has an 11.4:1 SWR at 450 MHz. Can we trim the three elements for SWR below 2:1 and at least 7 dBi of forward realized gain across 420–450 MHz?

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/yagi-narrow.svg">
  <img src="docs/figures/yagi.svg" alt="At 450 MHz, trimming the Yagi raises forward realized gain from 1.93 to 7.31 dBi and lowers SWR from 11.44 to 1.85 on a 50 Ω line. At 420 MHz it costs 0.8 dB. The patterns use equal incident power.">
</picture>
</p>

PyTorch optimized at just the three frequencies marked by dots. Rounded to the nearest millimetre, the [new lengths](examples/README.md#trim-a-70-cm-yagi) are **345, 320 and 282 mm** from reflector to director. We checked the design in Fortran NEC-2 at 1 MHz intervals. **All 31 points met both targets.**

The [trimmed Yagi’s report](docs/validation.md#a-complete-report-comparison) matched NEC2DX exactly on all **6,582 lines** outside the banner and timings. NEC-Neo also passed [104 of 105 and 80 of 82 models](docs/validation.md#does-it-reproduce-nec-2) in two public development sets.

## Install and run the optimizer

Run these commands from the source directory with Python 3.10 or newer.

```sh
python -m pip install .
python examples/trim_yagi.py
```

The [Python example](examples/trim_yagi.py) rewards mean forward realized gain and penalizes SWR above 1.8 to leave room for rounding.

```python
excess = (swr - 1.8).clamp_min(0)
penalty = 10 * excess.square().sum()
loss = penalty - gain_dbi.mean()
loss.backward()
```

One backward pass gives the gradient for all three lengths. [Let the spacings vary too](examples/optimize_yagi.py) and PyTorch tunes five dimensions.

## Run an existing model

Export a [plain NEC-2 file](docs/cli.md#use-a-model-from-an-antenna-editor) from your GUI, or compare the [original](examples/yagi-original.nec) and [trimmed](examples/yagi-trimmed.nec) Yagis. NEC-2 is the default solver.

```sh
cd examples
nec-neo yagi-trimmed.nec -o yagi.out
```

## When segmentation changes the answer

On a [doublet fed with ladder line](examples/README.md#routed-doublet), doubling the segment count changed the predicted input impedance by **41 Ω with NEC-2** and **1.2 Ω with Galerkin**.

NEC-2 tests the field equation at segment centres. Galerkin, the solver we used to optimize the Yagi, integrates it along the wire. Try `--solver galerkin` on the same deck, or [switch solvers in Python](docs/solver-interface.md).

## Status and limits

**0.1.0rc1** runs locally on the CPU. [Public release](docs/release.md#before-publication) awaits a license and provenance review. See [supported cards](docs/cards.md) and [known differences](docs/validation.md#what-still-differs).

Galerkin is experimental. We’re using [NEC-4 and NEC-5 validation cases](docs/validation.md#beyond-nec-2) to study close wires, stepped diameters and feeds. Comparable accuracy is a research goal.

[Python guide](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Validation](docs/validation.md) · [Release notes](CHANGELOG.md)
