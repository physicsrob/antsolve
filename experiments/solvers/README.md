# Testing the shared solver interface

**The same deck and Python design can drive either calculation.** The [design guide](../../docs/solver-interface.md) shows both entry points. Both paths return the installed types and share the deck scheduler, report writer and measurement code. The installed package includes both methods. Calls without an explicit method use Antsolve. Choose `antsolve.compat` or `NEC2()` for historical conventions. The replay and validation programs live in this directory.

```python
from pathlib import Path
from antsolve import parse_program
from antsolve import NEC2, DefaultSolver

program = parse_program(Path("benchmarks/models/half.nec").read_bytes())
for solver in (NEC2(), DefaultSolver()):
    result, = solver.execute(program)
    print(result.solver, result.impedances[0])
```

A request for `subdivisions=2` splits each supplied interval into two pieces. A tuple gives one count per original segment in deck order or `mesh.segments` order. Its size must fit every solved job. Antsolve then resolves free ends and junctions internally. Both methods report at the requested locations.

See the [architecture review](../../docs/solver-architecture-review.md) for the boundaries between the solver, scheduler, circuits and measurement code. It includes an [end-to-end example](study.py) and [gradient cost measurements](resources.py). For saved systems, check [which jobs need a new `WG`](checkpoints.md#which-file-belongs-to-which-solver). Both NEC-2 formats are unchanged.

The [default solver](default/README.md) combines [analytical wire integration](../integration/paths.md) with a local correction for circular conductors, refined ends and junctions, and a short-distance radiation series. The [integration study](../integration/README.md) isolates the original line equation and includes [independent reference matrices and derivatives](../integration/reference.md).

The [RC2 robustness survey](robustness/README.md) reproduces missed wire contacts, excess power over finite ground and a geometry derivative that depends on wire order. It includes small decks and proposed regression tests.

## What runs today

Use `NEC2()` on the original cuts for historical reproduction. It delegates to the [installed executor](../../antsolve/backend.py). Refining a wire selects collocation on the new pieces and evaluates results at the original reporting locations. `DefaultSolver()` integrates along each wire against the same sinusoidal functions that represent its current. Both use CPU float64 and complex128. Both retain the installed deck interpreter's [input scope](../../docs/backend.md).

| Feature | Shared behavior | What the solver determines |
| --- | --- | --- |
| [Wires and patches](surfaces.md) | [Independent radii](radii.md), oriented junctions, surface currents, wire contacts and original addresses | Both methods retain the magnetic surface tests. Antsolve integrates the wire equations, including the contribution from a joined face. |
| [Sources](discontinuity.md) | `EX 0`, `EX 1–3` plane waves, `EX 5` charge discontinuity | Use interval work, [incident electric field](../../tests/test_solver_incident.py) or the prescribed jump and endpoint work. |
| [Loads](loading.md) and [networks](circuits.md) | `LD 0–5`, `NT`, `TL`, multiple voltages and `CP` coupling | Conserve the original load support and evaluate terminal currents consistently with the drive. |
| [Ground](ground.md) and [kernel controls](controls.md) | Free space, perfect ground, Fresnel reflections, screens, [Sommerfeld ground](default/spectrum.md), `EK` and `KH` | An omitted `KH` uses one wavelength in NEC-2. Antsolve integrates every pair unless a cutoff is explicit. |
| Observations and outputs | Current and charge rows, `NE`, `NH`, `XQ`, `RP 0–6`, receiving and impedance sweeps, both listing layouts and plot files | Report physical values derived from the actual solution. The [scheduler](../../antsolve/backend.py) decides when a new solution is needed. |
| [Saved systems](checkpoints.md) | `WG`, `GF` and `NX`, including subsequent attachments | Use the same method and compatible wire cuts to restore a factorization. Only NEC-2 on the input cuts uses native NGF bytes. |

For Python designs both methods support one voltage rise, scalar or vector frequencies, independent trainable radii and optional [physical series components](loading.md#attach-a-component-to-physical-points). Choose `ground=None`, `PerfectGround()` or `antsolve.design.Soil`. Keep all metal above the plane when modeling ground. The [design adapter](../../antsolve/solvers/design.py) returns a `antsolve.design.Solution`. The [measurement tests](../../tests/test_solver_measurements.py) cover integrated power, surface fields and changes under refinement. A finite-soil power budget needs a separate measure of absorption.

The [capability audit](coverage.md) runs 87 complete programs covering all 35 card names in the interpreter, including circuits, surfaces, incident waves, soil and restarts. The smaller replay below concentrates on scheduling and the reuse of prepared systems. The [separate refinement check](coverage.md#changing-the-numerical-cuts) includes one unconnected crossing where both methods reject bisection and accept an explicit three-way split. The sets overlap. Neither is an independent estimate of accuracy on unseen antennas.

## Replay on existing inputs

The [replay](replay.py) checks the same cases after each change. The [individual outcomes](replay.csv) include the action, preparation and excitation counts for each program. A run here means one deck in one input dialect. The two smoke profiles share designs, and the control sequences repeat a single antenna. These counts measure behavior on known inputs and have no bearing on the independent 99% target.

| Suite | Compatibility matches | NEC-2 matches via shared wire code | Antsolve runs completed | Antsolve actions compared to fresh solves |
| --- | ---: | ---: | ---: | ---: |
| [Smoke kits](../../compatibility/smoke/README.md), 12 decks in two profiles | 24/24 | 24/24 | 24/24 | 44 |
| [Card-order probes](../../compatibility/sequences/README.md) | 81/81 | 81/81 | 81/81 | 222 |
| Yagi, offset dipole, crossed wires, parallel pair, bend, fan, loop and explicit doublet | 8/8 | 8/8 | 8/8 | 8 |
| **Total** | **113/113** | **113/113** | **113/113** | **274** |

* Each NEC-2 run matched the existing Python backend's entire listing after removing timing lines. The final file maps matched as well. Both calls use the same historical executor. This checks the adapter. The [development replay](../../compatibility/acceptance/check.md) separately checks the package against the historical references.
* For a stronger test, bypass that executor and run NEC-2 through the same wire preparation and measurement code as Antsolve on the original cuts. On all 113 runs the original writer still produced the same untimed listing and file map. The replay checks currents, charge, feed impedance, power, load loss, overlap warnings and observation coordinates and values before printing. The 274 actions use 219 preparations and 227 drives.
* For Antsolve, compare the scheduled program, original tag and segment addresses, complex drive voltages, observation positions and independently parsed report table identities, widths and row counts against the NEC-2 run. Then force a fresh Antsolve matrix and excitation for every action and compare currents, charge, power, impedance and fields to the reused calculation. Both methods use 219 preparations and 227 drives for 274 actions. The other 47 actions only need observations.
* The earlier Galerkin replay completed 97 cases. The extra two Sommerfeld examples and 14 programs with active kernel controls now have [soil integration tests](../../tests/test_solver_ground_integrals.py) and [separate matrix and field checks](../../tests/test_solver_controls.py).

## Checks that can catch a shared mistake

The [physical checks](default/README.md) compare the current calculation with cylindrical references, integrated outward power and measured admittance. They repeat the [single-step dipole](validation/step.nec) that violated reciprocity with the earlier extended kernel. Antsolve passes the exchange check on that example and 53 more. See [how we chose the default solver](../../docs/galerkin.md).

The [sampling tests](../../tests/test_solver_sampling.py) independently expand the dipole to 42 and 63 intervals with a complex voltage at segment 11 or 7. The reference locates each original center by physical distance. It integrates the current over the drive with 12-point quadrature for the work calculation. Both listing layouts retain the 21 original current rows and the selected charge rows. A second test changes the number of requested samples from 21 to seven with the internal cuts fixed. The original off-center port stays put.

The [design tests](../../tests/test_solver_design.py) use three independent input pairs, compare full complex fields, and split three equal thirds of a voltage span into one, three and two pieces. Six individual deck sources provide a separate check on total voltage, work and complex phase. For the coarse doublet, integration of the two far-field components at orders 12 and 24 gives radiated-to-accepted ratios of 1.620669 for NEC-2 and 1.000000005 for Antsolve. With 0.7 mm arms on a 1 mm feeder, the [direct quadrature test](radii.md#check-the-equation-independently) catches an error that a power ratio close to one can hide. The [passive-region result](../galerkin/flux.md) explains why a balanced total is insufficient.

The same tests start with an inference-only mesh evaluation, then compare a fresh gradient on fixed cuts against centered differences and forward and reverse PyTorch transforms. This caught an inference tensor retained by the original quadrature cache. The [cache](../../antsolve/solvers/sinusoidal.py) now keeps numerical values outside PyTorch and creates the tensors in the current context.

The [basis test](../../tests/test_solver_basis.py) passes a real 20-unknown piecewise-linear dipole solution through both adapters. Deliberate errors in the current vector, field batch, load power and overlap flag are detected. The [program tests](../../tests/test_solver_deck.py) cover factor lifetimes, a late mesh mismatch, plot data, saved systems, process transfer and an unconnected crossing where extra cuts would create a spurious junction.

## Reproduce

From the repository root with NumPy and CPU PyTorch installed, run

```sh
make test-solvers
make test-solver-coverage
make test-solver-refinement
```

The first target runs the solver tests and checks the 113-case replay. The second reruns the full capability audit, including the larger arrays and Sommerfeld examples. The third checks both methods with twice the internal wire resolution. To inspect a new replay independently, run `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python -m experiments.solvers.replay`. It writes CSV to standard output. The interface tests need no compiler, reference binaries, downloads or personal models.


### Compare two local builds

The optional [snapshot script](snapshot.py) writes one JSON record per case, solver path and resolution. Each completed case includes separate SHA-256 digests for unrounded arrays, the report without timing records, saved systems and side files. A rejection records its reason. Keep machine, library versions, input programs and thread counts the same for a direct comparison.

```sh
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m experiments.solvers.snapshot > snapshot.jsonl
sha256sum snapshot.jsonl
```

Run once in each checkout with separate output files. A diff locates changed cases. Numerical significance depends on the quantity and the [comparison criteria](../../compatibility/acceptance/criteria.md). The [release verification](../../compatibility/acceptance/evidence/rc1/README.md#moving-both-solvers-into-the-package) records a comparison with the reviewed development build.
