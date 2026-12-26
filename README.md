# Antsolve

Antsolve is a free, open-source antenna simulator. You can start with an [existing NEC-2 file](#run-an-existing-model), or describe your antenna using a more modern [Python API](docs/design.md).

Like NEC-2, Antsolve uses a numerical technique called the [method of moments](docs/how-it-works.md) to solve Maxwell's equations. The current flowing through each part of an antenna produces an electromagnetic field that influences the current everywhere else. The method of moments turns these interactions into a system of linear equations that can be solved simultaneously for the amplitude and phase of the currents throughout the antenna.

In NEC-2, you can model the metal mast supporting a Yagi as a wire. The thin-wire approximation assumes that current flows along the length of the mast and is uniformly distributed around its circumference. Antsolve's [surface model](docs/assemblies.md) allows current to flow around the mast as well as along it, and to be stronger on one side than the other.

Antsolve can also calculate how dielectric materials polarize in response to an electric field. This lets you model things like the insulation on a wire or the concrete wall alongside a run of ladder line.

On a perfectly conducting wire, the component of the electric field parallel to the wire must be zero away from the feed. NEC-2 divides each wire into segments and checks this condition at the center of each segment. Antsolve's default solver uses a technique called Galerkin testing, which checks the same condition by integrating the field over a stretch of wire.

Antsolve also automatically subdivides segments near bends, junctions and wire ends. Together, these improvements make the calculation less sensitive to exactly how you divide up the antenna. For example, in [this model of a doublet fed with ladder line](examples/README.md#routed-doublet), doubling the number of segments changes the predicted input impedance at 7.1 MHz by 41 Ω in NEC-2 and just 0.09 Ω in Antsolve.

At each frequency, Antsolve calculates the currents throughout the antenna, the impedance at the feed point, and the radiation pattern -- how much gain you get in each direction.

One interesting consequence of using PyTorch for the calculations is that the simulation is differentiable. You can ask, for example, how sensitive the gain of a Yagi is to the length and position of each of its elements, and get all of those derivatives in a single backward pass. An optimizer can then use those derivatives to **work backwards from a design goal to a cut list**.

## Example: Suppressing the rear lobes of a 14-element Yagi

As an example of how Antsolve can help an antenna designer, consider [Martin Steyer’s (DK7ZB) 14-element Yagi for the 70 cm band](https://dk7zb.darc.de/PVC-Yagis/14-Ele-70cm.htm). Suppose you want to optimize its front-to-rear ratio by changing just the lengths and positions of the elements on the same 3 m boom.

A deep null straight back can hide a strong lobe off to one side. So for this example, the front-to-rear ratio is defined as the difference between the forward gain and the highest gain anywhere from 90° to 270° in the horizontal plane.

The [optimizer](examples/yagi_rejection.py) has 26 variables to work with -- the lengths of all 14 elements and the positions of the 12 interior elements. The goal is to improve the front-to-rear ratio at 430, 435 and 440 MHz while maintaining good forward gain and a low SWR.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/rejection-narrow.svg">
  <img src="docs/figures/rejection.svg" alt="Antsolve predicts that the lowest front-to-rear ratio across 430–440 MHz rises from 19.7 to 29.0 dB. At 440 MHz the forward lobes nearly coincide and the redesigned Yagi’s rear lobes are smaller.">
</picture>
</p>

Once the optimizer finishes, the script rounds the [cut list](docs/yagi.md#cut-list) to the nearest millimeter and simulates both antennas on a finer mesh at 41 frequencies across the band.

One concern with optimizing an antenna using a simulator is that you might inadvertently optimize for some peculiarity of the simulator itself. One way to check for this is to run the [original](examples/yagi-dk7zb.nec) and [redesigned](examples/yagi-default.nec) antennas through a different simulator. Here's how [Fortran NEC-2](docs/validation.md#a-complete-report-comparison) compares.

| Minimum front-to-rear ratio across 430–440 MHz | Original | Redesign | Improvement |
|---|---:|---:|---:|
| Antsolve | 19.73 dB | 28.96 dB | 9.2 dB |
| Fortran NEC-2 | 18.93 dB | 25.79 dB | 6.9 dB |

With 23 segments per element, both simulators predict at least 16.2 dBi of forward realized gain and an SWR below 1.45:1 for the redesigned antenna at all 41 frequencies.

Interestingly, [varying the number of segments per element](docs/yagi.md#changing-the-mesh) from 15 to 27 has virtually no effect on Antsolve's predicted improvement in rear rejection. NEC-2's prediction varies from 6.4 to 8.7 dB.

These are free-space simulations -- neither model includes the boom itself, the mast or the feed line. The redesigned antenna hasn't been measured.

## What happens when you add the mast?

When you mount the redesigned Yagi for vertical polarization, the elements run parallel to the mast. Even if the mast is electrically isolated from the antenna, currents induced in the metal can change the radiation pattern.

In [this example](docs/yagi.md#rear-rejection-with-an-offset-mast), the mast is a metal pipe 40 mm in diameter. The plots show the Yagi on its own and with the mast 20 cm to either side of the boom’s midpoint.

<p>
<picture>
  <source media="(max-width: 720px)" srcset="docs/figures/yagi-mast-narrow.svg">
  <img src="docs/figures/yagi-mast.svg" alt="At 440 MHz, adding the mast changes SWR from 1.13 to 1.20 and reduces front-to-rear rejection from 29.1 to 21.7 dB. Moving the mast to the other side mirrors the horizontal pattern.">
</picture>
</p>

At 440 MHz, adding the mast changes the SWR only slightly but reduces the front-to-rear ratio by 7.4 dB.

Of course, the mast also affects the original DK7ZB design. With both antennas mounted the same way, the minimum front-to-rear ratio across the band is 17.5 dB for the original and 21.7 dB for the redesign. So the redesign still gives you a 4.2 dB improvement, compared with 9.2 dB without the mast.

Moving the mast to the other side leaves both the SWR and front-to-rear ratio unchanged.

If you're trying to suppress interference from a particular station, though, it matters which side you choose. For a station directly to your left, you get 8.3 dB more rejection with the mast on the right. For a station 150° to your left, you get 8.2 dB more rejection with the mast on the left.

## Install and run the optimizer

Antsolve requires Python 3.10 or newer. On a Mac, you'll need Apple silicon. On Linux, you can [skip the NVIDIA libraries](docs/package.md#linux-cpu-only-installation) for a smaller download.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install antsolve
```

In Windows PowerShell, replace the first two commands with `py -m venv .venv` and `.\.venv\Scripts\Activate.ps1`.

If you have a [NEC-2 file](#run-an-existing-model), you can run it from the command line.

```sh
antsolve myantenna.nec
```

### Model a dipole in Python

Here's how to calculate the feed point impedance of a dipole for the 20 m band. The tips are 10 m apart, with a 5 cm gap at the feed.

```python
from antsolve.design import Point, Voltage, solve, wire

a, b = Point(-0.025, 0, 0), Point(0.025, 0, 0)
arms = {
    "left": wire(Point(-5, 0, 0), a, radius=0.001),
    "right": wire(b, Point(5, 0, 0), radius=0.001),
}
dipole = solve(arms, Voltage(minus=a, plus=b), frequency_hz=14.2e6)
z = dipole.impedance_ohm
print(f"{z.real:.1f} {z.imag:+.1f}j ohms")
```

At 14.2 MHz the predicted impedance in free space is 67.0 − j34.4 Ω.

### Reproduce the Yagi optimization

Save [yagi_rejection.py](https://raw.githubusercontent.com/physicsrob/antsolve/v0.5.0/examples/yagi_rejection.py) to your working directory, then run

```sh
python yagi_rejection.py
```

The optimizer takes a few minutes to run. It prints a cut list for the redesigned antenna, followed by a comparison of the two designs across 41 frequencies from 430 to 440 MHz.

```text
Design       Min front/rear    Min realized gain    Max SWR (50 ohms)
DK7ZB             19.73 dB            16.11 dBi          1.72:1
Redesign          28.96 dB            16.28 dBi          1.39:1
```

If you're primarily interested in one end of the band, try changing the three frequencies in `TARGET_MHZ` near the top of [the script](examples/yagi_rejection.py) and see how the design changes.

### Which element lengths matter most for forward gain?

Returning to the original DK7ZB design, the first two directors are 306 mm and 301 mm long. If you accidentally cut one of them a millimeter short, does it matter which one?

You could investigate this by varying the length of each element individually and repeating the simulation. With a differentiable simulator, you can calculate the sensitivity of the forward gain to the length of every element in a single backward pass, then rank them in order of importance.

Here's how you might do that in Python, averaging the forward gain in dBi at 430, 435 and 440 MHz. Run it in the same directory as `yagi_rejection.py`.

```python
from antsolve.design import solve
from yagi_rejection import POSITION_MM, LENGTH_MM, TARGET_MHZ, mesh, yagi

lengths = LENGTH_MM.clone().requires_grad_()
rods, feed = yagi(POSITION_MM, lengths)

antenna = solve(rods, feed, mesh=mesh(19), frequency_hz=TARGET_MHZ * 1e6)
gain = antenna.gain(azimuth_deg=0, elevation_deg=0)
mean_gain_dbi = (10 * gain.log10()).mean()

mean_gain_dbi.backward()

names = ["Reflector", "Driven"] + [f"Director {i}" for i in range(1, 13)]
for i in lengths.grad.abs().argsort(descending=True)[:3].tolist():
    print(f"{names[i]:14} {lengths.grad[i]:+.4f} dB/mm")
```

```text
Director 1     +0.0119 dB/mm
Director 10    -0.0084 dB/mm
Director 9     -0.0079 dB/mm
```

The second director didn't even make the top three. Its sensitivity is just +0.0016 dB/mm, compared with +0.0119 dB/mm for the first. So a small cutting error on the first director has about seven times as much effect on forward gain as the same error on the second.

Interestingly, the next two most sensitive elements are near the opposite end of the boom. The signs tell you that you could increase forward gain by lengthening the first director or shortening the ninth and tenth.

Even the most sensitive cut is fairly forgiving, though. Shortening the first director from 306 to 305 mm and repeating the simulation gives a loss of just 0.012 dB, almost exactly what the gradient predicts.

Of course, a change that improves forward gain might make the SWR or rear rejection worse. That's why the Yagi optimizer above considers all three together.

## Run an existing model

If you already have a collection of NEC-2 files, you can use them directly with Antsolve. If you use an antenna editor such as 4nec2, [export a plain NEC-2 file](docs/cli.md#use-a-model-from-an-antenna-editor) with any variables and formulas evaluated first.

You can download the [original DK7ZB Yagi](https://raw.githubusercontent.com/physicsrob/antsolve/v0.5.0/examples/yagi-dk7zb.nec) or the [redesigned antenna](https://raw.githubusercontent.com/physicsrob/antsolve/v0.5.0/examples/yagi-default.nec) as a NEC-2 file. To simulate the redesign, [install Antsolve](#install-and-run-the-optimizer) and run the following command in the directory where you saved `yagi-default.nec`.

```sh
antsolve yagi-default.nec -o yagi.out
```

By default, Antsolve uses its own solver and produces a report in the familiar NEC-2 format. If you'd like to reproduce a calculation performed with NEC-2, Antsolve also includes an implementation of the original NEC-2 solver.

```sh
antsolve --compat yagi-default.nec -o yagi-nec2.out
```

For the two Yagis, compatibility mode reproduces [all 29,602 radiation pattern rows and 82 feed point rows](docs/validation.md#a-complete-report-comparison) from the original Fortran NEC-2 implementation. Across [two larger collections of public NEC-2 models](docs/qualification.md), it passes 104 of 105 and 80 of 82 test cases respectively.

You can also [load an existing NEC-2 file from Python](docs/backend.md) and work directly with the calculated currents, impedances and fields, without having to parse a text report or rewrite the antenna design in Python.

## How close are the predictions to measurements?

The [antenna validation report](docs/antenna-validation.md) compares Antsolve, NEC-2 and OpenNEC against published measurements from 19 experiments. For each experiment, it describes the physical setup, how each simulator models it, and how closely the predictions agree with the measurements.

For example, the National Bureau of Standards [measured six Yagis at 400 MHz](docs/antenna-validation.md#1-yagi-arrays-at-400-mhz). All three simulators predict forward gain to within 0.3 dB on average. The [rear lobes](docs/yagi.md#rear-lobes-on-the-range) are more difficult to predict. For the four longest Yagis, Antsolve predicts the front-to-rear ratio to within 1.4 dB. For the shortest, it's off by nearly 7 dB.

In [another experiment at Ohio State University](docs/antenna-validation.md#15-wire-loop-with-a-dielectric-block), placing a block of dielectric material inside a loop antenna lowered its resonant frequency by 9.4%. Antsolve predicts a 9.6% reduction. Neither NEC-2 nor OpenNEC can include the block in the model.

The report also covers insulated wires, transmission lines, thick conductors, antennas mounted on metal enclosures and several other situations where the choice of physical model matters.

For a shorter overview, see [where the models agree, where they differ, and the biggest remaining limitations](docs/accuracy.md).

## Status and license

The current release is [**0.5.0**](https://pypi.org/project/antsolve/0.5.0/).

Antsolve is distributed under the [Apache License 2.0](LICENSE). Third-party antenna designs and measurement data retain their original licensing terms. See [NOTICE](NOTICE) for attribution.

If you use Antsolve in published research, [CITATION.cff](CITATION.cff) contains the information you need to cite it.

Antsolve is an independent project and is not affiliated with Lawrence Livermore National Laboratory (LLNL).

---

[Documentation](docs/README.md) · [How the solver works](docs/how-it-works.md) · [Python API](docs/design.md) · [Command line](docs/cli.md) · [Examples](examples/README.md) · [Supported NEC-2 cards](docs/cards.md) · [Release notes](CHANGELOG.md)
