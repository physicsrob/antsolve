# From fields to measured antennas

A 203.2 mm dipole loses almost 79 MHz of resonant frequency when
covered in plastic. Two full solutions of Maxwell's equations put the
crossing within about 0.001 MHz of each other. A published measurement
is about 10 MHz higher. **What does each comparison tell us?**

Start with [the physical explanation](../../docs/coated-dipole.md).
The studies below take the calculation apart, track down what was
measured and specify a new experiment. The [solver guide](../../docs/how-it-works.md)
explains how the line, wire and surface models relate.

## Why the dipole changes

| Question | Calculation |
| --- | --- |
| How much can we predict by hand? | [A single cosine of current](balance/README.md) gives a 78.04 MHz drop with no fitted parameters. |
| Which parts of the jacket matter? | [Follow the crossing as permittivity changes](partition/README.md). The radial field accounts for 78.34 MHz. The axial field accounts for 0.32 MHz. |
| Could both results hide a mesh error? | [Solve again using only the surfaces](sheet/README.md). Compare complex admittance, power, current and charge at the sharp rim. |
| What happens at a cut? | [Move a dielectric edge past two prescribed charges](transition/README.md). Even a charge on bare wire polarizes nearby plastic. |
| Could wire loss shift the crossing? | [Resolve the metal, cladding and dielectric loss](resistance/README.md). Copper moves the zero by about −0.22 MHz. |

## What survives a comparison with hardware?

[The 1982 record](paper/README.md) gives the dimensions in inches.
[Later editions](fixture/README.md) reproduce the same measurements.
[Matching symbols away from resonance](registration/README.md)
predicts a shift of about 13 MHz between the 1982 and 2001 plots.
Keep those readings separate. A rectangle around a printed symbol
represents the precision of reading that plot. It says nothing about
the calibration of the instrument.

* [The eight-inch reconstruction](eight/README.md) tests all 40 readings
  at their own coordinates. The two conductance and nine susceptance
  misses matter even when the zero looks convincing.
* [Vary the jacket ends, feed and dimensions](delta/README.md).
  [Compare other published predictions](independent/README.md) and
  [test the effect of cutting off a time-domain response](blanking/README.md).
  The computed curves and the measured dots are separate evidence.
* [Move a coax reference plane](coax/README.md) or
  [include the edge of a ground plane](screen/README.md). An apparent
  shift can change sign. The coax model also missed a separate
  published frequency minimum by 2.55% against a 2% target.
  [Refining four cells at the tip](grid/README.md) moved that
  frequency by 45 MHz in a separate field calculation.
* [Bound the effect of a simple passive feed network](terminal/README.md).
  [Test what passivity and dispersion alone imply](causality/README.md).
  These calculations distinguish ruling out a specified circuit from
  identifying the physical fixture.
* [Predict an independent laboratory's bare and sleeved monopole](belgrade/README.md).
  Repeating the sparse sampling moves the predicted drop from 27.17
  to 19.30 MHz. The largest discrepancy is on the bare rod.
* [Strip one wire in stages](cut/README.md). At each frequency compare
  two groups of four readings to cancel a fixed linear network. The
  predictions and comparison program are ready for a new measurement.

## What changes on a pair of wires?

[The line calculation](../../docs/line-parameters.md) predicts
differential impedance and heat per metre for a straight, uniform
pair. [Solve the two jackets together](transverse/README.md) and
[cross-check on a mesh through air and dielectric](cross/README.md).
For a finite antenna, currents also depend on the feed, bends and
terminations.

* [Trace a wave along unequal jackets](guided/README.md) and
  [integrate the return current independently](guided_ref/README.md).
  A wave with +1 A and −1.10332 A on the metal carries the remaining
  +0.10332 A as displacement current, almost all in air.
* [Let charge move around a bend](bend/README.md) and
  [check with a Coulomb integral](ring/README.md). The peak charge
  changes sides even when the total energy barely changes.
* [Predict reflection at a dipole on a two-wire line](bench/README.md).
  Four of five comparisons with the 1962 experiment missed the
  prespecified tolerance. Those measurements concern bare metal.

## Can we trust a small difference?

[Refine the quantity being used](reliability/README.md). The input
impedance of a doublet changed by 0.0076% while the effect of the wall
changed by 13.6%. On bare wire [check the tangential electric field](local/README.md)
where the current solution must satisfy the boundary condition.

At 71 kHz a [static magnetic identity](static/README.md) exposed a
wrong sign in the response of a dielectric wall. [A driven antenna,
a block and a torus](loops/README.md) test the correction used in
Antsolve, including the material derivative and heating.

## Reproduce the comparisons

Run these commands from the root of the checkout.

```sh
make check-lab-evidence
python -B -S -m experiments.lab.check --verbose
make test-lab PY=python SCI=python
```

The first command tests the comparison methods and replays saved data,
including the diagrams. The second prints the underlying tables.
Both use only the Python standard library. A successful replay can
include a failed physical prediction. The third command exercises
the runtime and independent controls. Set `PY` to a Python with
Antsolve's dependencies and `SCI` to one with NumPy and SciPy. The
feeder test also needs a C++17 compiler. Each study documents its own
procedure for generating fresh solutions.

For a release, [match the installed wheel to its replay](release/README.md)
and [review the archive inventory](notices/README.md). Retain the
digests of the exact files alongside the results.
