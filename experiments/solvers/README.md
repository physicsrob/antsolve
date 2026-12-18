# Testing the shared solver interface

**The same deck and Python design can drive either calculation.** The [design guide](../../docs/solver-interface.md) shows both entry points. Both paths return the installed types and share the deck scheduler, report writer and measurement code. Method selection and the new numerical experiments remain in the checkout. Existing calls continue to use NEC-2.

```python
from pathlib import Path
from necneo import parse_program
from experiments.solvers import NEC2, Galerkin

program = parse_program(Path("benchmarks/models/half.nec").read_bytes())
for solver in (NEC2(), Galerkin()):
    result, = solver.execute(program)
    print(result.solver, result.impedances[0])
```

The input determines which measurements you get. The solver determines how to calculate them. For the exact same original segment locations, `subdivisions=2` splits each interval into two internal pieces. A tuple gives one count per original segment in deck order or `mesh.segments` order. The tuple must fit every solved job. Counts of one preserve the original mesh. All subdivision is explicit.

## What runs today

| Selection | Scope |
| --- | --- |
| `NEC2()` on the supplied deck cuts | The [historical executor](../../necneo/backend.py) with its full existing coverage. |
| `NEC2()` with extra cuts | NEC-2 collocation on refined wires with the original reporting intervals. It supports the shared cases below plus `EK`, `KH` and [GN 2](../../tests/test_solver_sommerfeld.py). Historical reproduction requires the original cuts. |
| `Galerkin()` | The [reduced wire kernel](../galerkin/README.md) with sinusoidal currents and integrated testing. Use equal wire radii and the method's own kernel settings. |

The two wire formulations handle ordinary voltage sources (`EX 0`), simultaneous complex drives, [lumped series loads](loading.md) (`LD 0`), free space, [perfect ground and homogeneous reflection-coefficient ground](ground.md) (`GN 1` and `GN 0`). They run ordered jobs, sweeps, current and charge selections, near E and H, ordinary `RP 0` patterns, `XQ` cuts, impedance sweeps and NEC2DX plot output. A change of output layout only affects reporting.

The shared wire path rejects patches, other loading laws, radial screens, non-voltage excitations, networks, `CP`, other pattern modes and saved systems. The parser can also reject a request. Galerkin explicitly refuses `GN 2`, active `EK` and a nondefault `KH`. The [kernel controls](controls.md) affect the matrix, field observations or both. The Galerkin experiment integrates every pair. Its near-field projector uses the bound ground settings without a distance cutoff. Both methods use CPU float64 and complex128, with the same historical wavelength and impedance constants. The [cylindrical](../galerkin/rims.md) and [surface](../bends/README.md) studies remain separate. No bends are rounded automatically.

For Python designs both methods support one voltage rise, scalar or vector frequencies and optional [physical series components](loading.md#attach-a-component-to-physical-points). Pass `ground=None`, `PerfectGround()` or `necneo.design.Soil`. Keep all metal above the plane. An unrefined, unloaded NEC-2 solve in free space or over soil uses the [installed implementation](../../necneo/design/solver.py). All paths produce the same `necneo.design.Solution`. The [measurement tests](../../tests/test_solver_measurements.py) cover integrated power, surface fields and changes under refinement. Soil absorption remains outside the power check.

Both input routes accept unequal radii with NEC-2. For Galerkin, use one common wire radius, including the drive. If optimizing that radius, supply the same tensor to all conductors. Independent parameters that agree at just one iterate would give derivatives outside the study's domain.

## Replay on existing inputs

The [replay](replay.py) checks the same cases after each change. The [individual outcomes](replay.csv) retain every refusal. A run here means one deck in one input dialect. The two smoke profiles share designs, and the control sequences repeat a single antenna. These counts measure behavior on known inputs and have no bearing on the independent 99% target.

| Suite | Default NEC-2 matches | NEC-2 matches via shared wire code | Galerkin runs completed | Galerkin actions compared to fresh solves |
| --- | ---: | ---: | ---: | ---: |
| [Smoke kits](../../compatibility/smoke/README.md), 12 decks in two profiles | 24/24 | 24/24 | 22/24 | 42 |
| [Card-order probes](../../compatibility/sequences/README.md) | 81/81 | 81/81 | 67/81 | 181 |
| Yagi, offset dipole, crossed wires, parallel pair, bend, fan, loop and explicit doublet | 8/8 | 8/8 | 8/8 | 8 |
| **Total** | **113/113** | **113/113** | **97/113** | **231** |

* Each NEC-2 run matched the existing Python backend's entire listing after removing timing lines. The final file maps matched as well. Both calls use the same historical executor. This checks the adapter. The [development replay](../../compatibility/acceptance/check.md) separately checks the package against the historical references.
* For a stronger test, bypass that executor and run NEC-2 through the same wire preparation and measurement code as Galerkin on the original cuts. On all 113 runs the original writer still produced the same untimed listing and file map. The replay checks currents, charge, feed impedance, power, load loss, overlap warnings and observation coordinates and values before printing. The 274 actions use 219 preparations and 227 drives.
* For Galerkin, compare the scheduled program, original tag and segment addresses, complex drive voltages, observation positions and independently parsed report table identities, widths and row counts against the NEC-2 run. Then force a fresh Galerkin matrix and excitation for every action and compare currents, charge, power, impedance and fields to the reused calculation. The 231 actions used 185 preparations and 191 drives. The 40 remaining actions only needed observations.
* The original [free-space replay](../../docs/solver-interface.md#moving-into-the-package) completed 66 cases on both experimental paths. Of the 16 Galerkin refusals today, two use Sommerfeld ground and 14 exercise active `EK` or nondefault `KH`. The [mixed cases](../../tests/test_solver_controls.py) check that unsupported combinations fail before the first solve, even if the control appears later. Solver choice never changes after an error.

## Checks that can catch a shared mistake

The [sampling tests](../../tests/test_solver_sampling.py) independently expand the dipole to 42 and 63 intervals with a complex voltage at segment 11 or 7. The reference locates each original center by physical distance. It integrates the current over the drive with 12-point quadrature for the work calculation. Both listing layouts retain the 21 original current rows and the selected charge rows. A second test changes the number of requested samples from 21 to seven with the internal cuts fixed. The original off-center port stays put.

The [design tests](../../tests/test_solver_design.py) use three independent input pairs, compare full complex fields, and split three equal thirds of a voltage span into one, three and two pieces. Six individual deck sources provide a separate check on total voltage, work and complex phase. For the coarse doublet, integration of the two far-field components at orders 12 and 24 gives radiated-to-accepted ratios of 1.620669 for NEC-2 and 1.000000005 for Galerkin. The [passive-region result](../galerkin/flux.md) explains why a balanced total is insufficient.

The same tests start with an inference-only mesh evaluation, then compare a fresh gradient on fixed cuts against centered differences and forward and reverse PyTorch transforms. This caught an inference tensor retained by the original quadrature cache. The [cache](../galerkin/sinusoidal.py) now keeps numerical values outside PyTorch and creates the tensors in the current context.

The [basis test](../../tests/test_solver_basis.py) passes a real 20-unknown piecewise-linear dipole solution through both adapters. Deliberate errors in the current vector, field batch, load power and overlap flag are detected. The [program tests](../../tests/test_solver_deck.py) cover factor lifetimes, late unsupported requests, plot data, saved systems, process transfer and an unconnected crossing where extra cuts would create a spurious junction.

## Reproduce

From the repository root with NumPy and CPU PyTorch installed, run

```sh
make test-solvers
```

This runs the tests and checks the replay against the recorded CSV. To inspect a new replay independently, run `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m experiments.solvers.replay`. It writes CSV to standard output. The interface tests need no compiler, reference binaries, downloads or personal models.
