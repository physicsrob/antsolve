# Antsolve

We’re building a free, open-source successor to NEC-2 that can **work backwards from a design goal to a cut list**.

Run a NEC-2 deck from your antenna editor, or describe the antenna in Python. Both use the same [default solver](docs/solver-interface.md). With a Python wire design, one PyTorch backward pass tells you how changing *every* length and spacing affects your goal. Use **compatibility mode** for the historical NEC-2 calculation and report.

[How Antsolve models an antenna](docs/how-it-works.md) follows a doublet that appears to radiate 1.62 watts for every watt it accepts. You can [check that figure from the radiation pattern](docs/diagnostics.md#integrate-a-deck-pattern).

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

**Which two cuts matter most for SWR?** In a [separate design study](docs/tolerances.md) using compatibility mode, gradients pointed to the first two directors. Tightening those lengths from ±1 to ±0.5 mm gave a predicted **50%** reduction in total SWR variance. Fortran simulations of 256 builds gave **49%**.

**[How close do NEC-2, OpenNEC and Antsolve get to real antennas?](docs/accuracy.md)** All three came within 0.3 dB of measured forward gain on average across six NBS Yagis. OpenNEC came closest on an insulated dipole. Antsolve cut the average error in feed admittance by about two thirds on a monopole mounted on a metal box. It also predicted the [beam reversal caused by a nearby dielectric sphere](docs/accuracy.md#can-a-nearby-object-reverse-the-beam).

[Read the antenna validation report (PDF, 27 pages)](docs/Antsolve-antenna-accuracy.pdf) for the setups, models and measurements from all 19 experiments.

## Install and run the optimizer

From the source directory with Python 3.10 or newer, run

```sh
python -m pip install .
python examples/yagi_rejection.py
```

The [Python example](examples/yagi_rejection.py) builds the rods from the published dimensions and places a voltage source across the 12 mm gap. Here’s how to solve the starting design and get the gradient of forward gain with respect to all 14 rod lengths.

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

## Run an existing model

Export a [plain NEC-2 file](docs/cli.md#use-a-model-from-an-antenna-editor) from your GUI, or try the [redesign](examples/yagi-default.nec).

```sh
cd examples
antsolve yagi-default.nec -o yagi.out
```

Add `--compat` to reproduce NEC-2. On the two Yagi decks, compatibility mode matched [all 29,602 pattern rows and 82 feed rows](docs/validation.md#a-complete-report-comparison) from Fortran NEC2DX. It passed [104 of 105 and 80 of 82 models](docs/validation.md#does-it-reproduce-nec-2) in two public development sets.

## Why change the solver?

On a [doublet fed with ladder line](examples/README.md#routed-doublet), doubling the segment count changed input impedance by **41 Ω with NEC-2** and **0.09 Ω with Antsolve**.

Put that doublet in free space and widen the line by 1 mm. With NEC-2, the feed voltage and current imply a rise in resistance, while the radiated power implies a fall. Antsolve gives [the same 0.18 Ω drop both ways](docs/galerkin.md#checking-a-change-in-a-design).

Antsolve integrates the field equation along the wire using Galerkin testing. It resolves current near open ends and bends and accounts for the wire’s circular cross section in nearby interactions. We checked the answers against [independent cylinder solutions, measurements and local power conservation](docs/galerkin.md).

How close can a metal support run alongside the feeder before it changes the feed impedance by 5%? For a [12 m floating tube in free space](docs/assemblies.md#a-ladder-line-beside-a-support), Antsolve predicted a **4.44 mm air gap**. A [separate calculation at that gap](docs/assemblies.md#where-does-the-impedance-change-reach-5) gave 5.001%.

**What changes when you insulate the feeder?** At 7.1 MHz, adding 0.5 mm of plastic to a [pair of wires 50 mm apart](docs/insulated-doublet.md#why-does-so-little-plastic-matter) lowered the predicted line impedance from **469 to 455 Ω**. A wall beside that line shifts the feed impedance [32% less with the insulation](docs/insulated-doublet.md). [Build the doublet in Python](docs/ladder-fed-doublet.md) and move the wall. This 3D calculation uses a thin-jacket approximation and requires a C++17 compiler.

**How much insulation should you strip?** On a [203 mm dipole](docs/coated-dipole.md), exposing 4 mm at each tip raised the predicted resonance by **9.37 MHz**. For [straight, symmetric dipoles](docs/insulation.md) Antsolve resolves the plastic touching the metal and the fields across a physical feed gap. For a [uniform pair of insulated wires](docs/line-parameters.md), compute the impedance, propagation speed and heat in each jacket.

**Does the size of the ground screen matter?** For [twelve measured rods](docs/accuracy.md#where-the-extra-detail-pays-off), modeling the square screen reduced Antsolve’s mean resistance error from 13.46 to 2.10 Ω at the measured resonances. Given only the dimensions, [the wire grids predicted frequency a little better](docs/accuracy.md#resonance-from-dimensions). Antsolve can follow current through a [metal joint](docs/tube-junctions.md) onto a [finite plate](docs/bond.md). It can also resolve a [coaxial feed](docs/coaxial-feed.md) on a circular screen or the [interface between two dielectrics](docs/material-interfaces.md).

## Status and limits

**0.1.0rc3** runs locally on the CPU. Antsolve warns about close parallel wires, open patch surfaces and wire-to-surface contacts. See [accuracy limits](docs/galerkin.md#where-to-check-a-result), [supported cards](docs/cards.md) and [compatibility differences](docs/validation.md#what-still-differs).

## License and credit

Antsolve’s code is available under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for attribution. Third-party antenna designs and measurement data retain their own terms.

If you build an application with Antsolve, we’d appreciate a credit in your documentation or About screen. If you publish simulation results, please [cite the version you used](CITATION.cff). Both are voluntary.

Antsolve is not affiliated with Lawrence Livermore National Laboratory (LLNL).

[Python guide](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Validation](docs/validation.md) · [Release notes](CHANGELOG.md)
