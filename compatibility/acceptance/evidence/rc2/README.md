# NEC-Neo 0.1.0rc2 verification

**Modern is the default on both interfaces.** Use `nec-neo --compat` on
the command line or `necneo.compat` in Python to repeat a NEC-2 calculation.
`Galerkin()` still selects Modern. There are two solvers and a single
implementation of each. The [upgrade notes](../../../../CHANGELOG.md)
also cover saved systems.

This record covers [the candidate source](../../../../antsolve/) at `9c0452e`.
The [verification record](verification.json) identifies the tested files
and environments. The local build passed its numerical and packaging
checks. [Distribution decisions](../../../../docs/release.md#before-publication)
remain with the owner.

## Why make the change?

* On eight [straight wire predictions](../../../../experiments/solvers/default/README.md#eight-predictions),
  the maximum complex impedance errors at the same requested cuts were
  0.033% for Modern and 1.51% for NEC-2. The reference used an independent
  spectral solution for open tubes with axial sheet current.
* We found an error at the transition to the far-ground approximation,
  changed the calculation and registered [eight more ground cases](../../../../experiments/solvers/default/ground-protocol.md#predictions-after-selecting-the-spectral-integral)
  before evaluating them. All passed. The largest impedance error with
  Sommerfeld ground was 0.015%. A deck with `GN 0` still requests the
  simpler reflection approximation.
* The [doublet with a physical line](../../../../experiments/solvers/default/README.md#feeder-and-bends)
  satisfied power balance both globally and around the passive bends
  to within 0.5% of source power. In [24 passive scattering checks](../../../../experiments/solvers/default/README.md#receiving-power)
  the largest energy discrepancy was below 0.00081%.
* We checked the spacing derivative of a [routed feed line](../../../../experiments/solvers/default/README.md#would-a-wider-feed-line-raise-the-resistance)
  by integrating radiated power at two nearby spacings in free space.
  For a 1 mm wider line, both the feed impedance and the radiated power
  predict a 0.178 Ω drop in resistance with Modern on the original cuts.
* On the six [measured NBS Yagis](../../../../docs/validation.md#how-close-is-the-prediction-to-a-real-antenna)
  mean absolute errors were 0.293 dB for Modern and 0.266 dB for NEC-2.
  These measurements give no clear winner.

The current [accuracy and cost guide](../../../../docs/galerkin.md) covers
the thin-wire assumption, open surfaces, wire contacts and soil. Modern
can be substantially slower. Measure the cost at the accuracy you need.

## What happened on the public models?

The [Modern replay](../../../../experiments/solvers/default/README.md#public-models)
used 192 registered free-field inputs. Modern ran 190 to completion.
Both rejections identify duplicate conductors. Among 149 programs on
which the radiated power could be integrated independently, ten differed
from the source budget by more than 1%. All ten carried an accuracy
warning. No input was edited to improve its score.

After adjusting wire field projection we reran all 34 models that
request electric or magnetic fields at points. All 623 actions and
1,376,445 field and pattern samples completed. Execution counts, request
sizes, warnings and recorded power checks agreed with the original
[program records](../../../../experiments/solvers/default/evidence/programs.csv).
Field values can change with the projection. We compared those separately
with an [independent line-current integral](../../../../experiments/solvers/default/README.md#wire-fields-from-the-feed-to-the-tip).

The [historical check](../../check.md) used the same candidate wheel
through the explicit compatibility entry points. It preserved all dev6
decisions with [zero regressions](summary.json). Each score below
requires the historical behavior, numbers, layout and auxiliary outputs.

| Public development set | Programs passing | Profiles passing | Outputs compared directly with dev6 |
| --- | ---: | ---: | --- |
| First | 104/105 | 185/186 | 185 identical untimed listings and one identical rejection |
| Second | 80/82 | 139/142 | 142 identical untimed listings |
| Spot | 5/5 | 10/10 | 10 identical untimed listings |

The comparison of the candidates followed the [dev9 procedure](../dev9/README.md#how-we-compared-the-two-builds).
We checked the inputs, exit statuses, standard error and file trees too.
Older and current model records agreed after excluding just the digest of
the raw candidate listing, which includes timings. Two failed native table
generations, a diagnostic from the native solver and one outlying printed
terminal value remain in the [recorded exceptions](../../check.md#accepted-development-exceptions).
These development sets cannot establish an independent 99% success rate.

The smoke set passed 12/12, generated variants 192/192 and ordered
sequences 81/81. The inventory passed 138/150. All 288 reference pairs
passed. Twelve cases lack a usable native comparison and remain separate
guarded checks. The sets overlap.

## The 14-element Yagi

We ran the [original](../../../../examples/yagi-dk7zb.nec) and
[new](../../../../examples/yagi-default.nec) cut lists at 41 frequencies
in the local Fortran NEC2DX build. Compatibility mode reproduced every
feed row and all 29,602 pattern rows. The remaining untimed differences
were signed zeros in 369 and 123 current rows respectively. The
[example records](examples.json) also cover the other five Yagi decks,
a quarter-wave vertical and a dipole over soil.

| Minimum front-to-rear ratio across 430–440 MHz | Original | Redesign |
| --- | ---: | ---: |
| Modern | 19.73 dB | 28.96 dB |
| Fortran NEC2DX | 18.93 dB | 25.79 dB |

In both solvers, the [whole-millimetre design](../../../../docs/yagi.md)
clears the target of 25 dB on this mesh. Modern found the limiting
frequency at 430 MHz and NEC2DX at 440 MHz. The check concerns a
simulation without a boom, mounts or a feed line.

## What else ran?

We tested the Python package in clean, detached worktrees. The solver
and compatibility checks used `9c0452e`. We then finished the
example, test and documentation updates and recorded the installed-wheel
timings. Commit `efa2f5e` supplied the final source archive,
package verification and both backend suites. The wheel bytes matched
across these builds, including the wheel from the compatibility run.

| Environment | Backend | Solver | Recorded replays |
| --- | ---: | ---: | ---: |
| Python 3.12.3, NumPy 2.5.5, PyTorch 2.13.0+cpu | 622 | 252 | 113 |
| Python 3.10.20, NumPy 2.2.0, PyTorch 2.6.0+cpu | 622 | 252 | 113 |

The [capability check](../../../../experiments/solvers/coverage.md)
completed 171 actions on 87 programs with both methods. When we
bisected every interval, both solvers rejected the one geometry where
this would join separate conductors. Splitting that input into thirds
preserved its topology and worked with both solvers. Separate checks
covered design, mesh selection, measurements, integration, bends and
86 native ground comparisons. The seven SciPy-dependent checks skipped
in the PyTorch-only wire suite ran with the scientific interpreter.

An earlier build failed the perfect-ground image test on PyTorch 2.6.
Large cancelling basis fields on short end segments made the result
depend on the observation batch. Modern now projects the physical current
and charge for ordinary wires. We kept the original tolerances, added
[mirror and tip checks](../../../../tests/test_solver_ground.py) and
verified both environments again. Compatibility mode retains the historical
wire field projection.

## Package and timing

The [archive check](../../../../docs/release.md#verify-a-build) verified
203 files, rebuilt an identical wheel and passed 42
tests against archived examples and guides. Each pip installation used
a new virtual environment with local dependency wheels. Both passed
`pip check` and produced matching vertical reports after timing lines
were removed. We checked all 99 installed modules against the wheel.
We transferred 76 results to the installed package twice, before and
after rendering their reports. All 152 transfers preserved both report
layouts and the requested files.

The final compatibility run took **15 min 22 s** with
five replay workers. Other numerical checks overlapped part of that
run. The backend suites took 8 min 19 s and
8 min 11 s on the two environments in table order.
The release check took 6 min 20 s. The earlier wheel passed the
compatibility check in 16 min 51 s. The wire field change after the
PyTorch 2.6 failure required a new wheel and another compatibility check.
See the
[verification record](verification.json) for individual elapsed times.
These are verification costs under concurrent load. We measured the
[Yagi search](../../../../docs/yagi.md#what-gradients-bought-us)
separately on one CPU core.
