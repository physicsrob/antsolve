# Testing the shared solver interface

**The same deck and Python design can drive either calculation.** The [design guide](../../docs/solver-interface.md) shows both entry points. This prototype is confined to the checkout. It changes no installed default, deck grammar or production equation.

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
| `NEC2()` on the supplied cuts | Delegates to the existing [deck executor](../../necneo/backend.py) or [wire solve](../../necneo/design/solver.py), preserving the installed calculation. |
| `Galerkin()` | The [reduced-kernel study](../galerkin/README.md) with the same sinusoidal current functions and integrated testing. Equal-radius, unloaded wires in free space. |
| `NEC2()` with extra subdivisions | An explicit research calculation using NEC-2 collocation on the refined wires. The original reporting intervals stay fixed. Historical reproduction requires the original cuts. |

The experimental deck path supports free-space wires with ordinary voltage sources (`EX 0`), including simultaneous complex sources, ordered jobs, frequency sweeps, current and charge selections, near electric and magnetic fields, ordinary `RP 0` patterns, `XQ` cuts, impedance sweeps and NEC2DX plot output. It rejects active ground, `GE 1`, patches, loads, extended kernels, a nondefault `KH`, other excitations, networks, `CP`, other pattern modes and saved factors. The parser can reject additional combinations before execution. Changing output layout cannot enable a calculation.

Both experimental formulations use the project's CPU float64 and complex128 conventions. The Galerkin calculation integrates the reduced wire kernel across all pairs. Its near-field observations use the existing free-space sinusoidal projector with the range cutoff disabled. This comparison retains the historical wavelength and impedance constants. The [cylindrical](../galerkin/rims.md) and [surface](../bends/README.md) studies remain separate. No bend has been rounded automatically.

For native designs the shared experiment supports one voltage rise and scalar or vector frequencies. An ordinary NEC-2 design can also use the existing `Soil` model. The prototype returns its own bound solution. Use its public field and port measurements. The installed diagnostics depend on private state of the installed solution. Converting those routines is part of the [integration plan](../../docs/solver-interface.md#moving-into-the-package).

Both input routes accept unequal radii with NEC-2. For Galerkin, use one common wire radius, including the drive. If optimizing that radius, supply the same tensor to all conductors. Independent parameters that agree at just one iterate would give derivatives outside the study's domain.

## Replay on existing inputs

The [replay](replay.py) checks the same cases after each change. The [individual outcomes](replay.csv) retain every refusal. A run here means one deck in one input dialect. The two smoke profiles share designs, and the control sequences repeat a single antenna. These counts measure behavior on known inputs and have no bearing on the independent 99% target.

| Suite | Default NEC-2 matches | NEC-2 matches via shared wire code | Galerkin runs completed | Galerkin actions compared to fresh solves |
| --- | ---: | ---: | ---: | ---: |
| [Smoke kits](../../compatibility/smoke/README.md), 12 decks in two profiles | 24/24 | 12/24 | 12/24 | 32 |
| [Card-order probes](../../compatibility/sequences/README.md) | 81/81 | 46/81 | 46/81 | 124 |
| Yagi, offset dipole, crossed wires, parallel pair, bend, fan, loop and explicit doublet | 8/8 | 8/8 | 8/8 | 8 |
| **Total** | **113/113** | **66/113** | **66/113** | **164** |

* Each NEC-2 run matched the existing Python backend's entire listing after removing timing lines. The final file maps matched as well. Both calls use the same historical executor. This checks the adapter. The [earlier Fortran verification](../../compatibility/acceptance/evidence/dev9/README.md) supplies separate compatibility evidence.
* For a stronger test, bypass that executor and run NEC-2 through the same wire preparation and measurement code as Galerkin on the original cuts. On all 66 supported runs the original writer still produced the same untimed listing and file map. The replay also compares the underlying numerical values for each action before printing.
* For Galerkin, compare the scheduled program, original tag and segment addresses, complex drive voltages, observation positions and independently parsed report table identities, widths and row counts against the NEC-2 run. Then force a fresh Galerkin matrix and excitation for every action and compare currents, charge, power, impedance and fields to the reused calculation. The 164 actions used 127 preparations and 133 drives. The 31 remaining actions only needed observations.
* Both experimental paths report the first unsupported condition in the same 47 runs. Loading accounts for 20, ground for 16 and kernel controls for 11. These are gaps in the experiment. Solver choice never changes after an error.

## Checks that can catch a shared mistake

The [sampling tests](../../tests/test_solver_sampling.py) independently expand the dipole to 42 and 63 intervals with a complex voltage at segment 11 or 7. The reference locates each original center by physical distance. It integrates the current over the drive with 12-point quadrature for the work calculation. Both listing layouts retain the 21 original current rows and the selected charge rows. A second test changes the number of requested samples from 21 to seven with the internal cuts fixed. The original off-center port stays put.

The [design tests](../../tests/test_solver_design.py) use three independent input pairs, compare full complex fields, and split three equal thirds of a voltage span into one, three and two pieces. Six individual deck sources provide a separate check on total voltage, work and complex phase. For the coarse doublet, integration of the two far-field components at orders 12 and 24 gives radiated-to-accepted ratios of 1.620669 for NEC-2 and 1.000000005 for Galerkin. The [passive-region result](../galerkin/flux.md) explains why a balanced total is insufficient.

The same tests start with an inference-only mesh evaluation, then compare a fresh gradient on fixed cuts against centered differences and forward and reverse PyTorch transforms. This caught an inference tensor retained by the original quadrature cache. The [cache](../galerkin/sinusoidal.py) now keeps numerical values outside PyTorch and creates the tensors in the current context.

The [basis test](../../tests/test_solver_basis.py) passes a real 20-unknown piecewise-linear dipole solution through both adapters. It also injects a short current vector and a field with one value for many directions. Both errors are rejected. The [program tests](../../tests/test_solver_deck.py) cover factor lifetimes, late unsupported requests, plot data, saved systems, process transfer and an unconnected crossing where extra cuts would create a spurious junction.

## Reproduce

From the repository root with NumPy and CPU PyTorch installed, run

```sh
make test-solvers
```

This runs the tests and checks the replay against the recorded CSV. To inspect a new replay independently, run `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m experiments.solvers.replay`. It writes CSV to standard output. The interface tests need no compiler, reference binaries, downloads or personal models.
