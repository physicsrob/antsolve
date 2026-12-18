# NEC-Neo antenna simulation backend

**NEC-Neo simulates antennas with double-precision PyTorch on the CPU.** Describe a wire antenna in [Python](docs/design.md) or run an existing [NEC-2 program](docs/backend.md). The backend returns currents, impedances, powers and fields, and writes NEC-2 reports for supported wire, surface and mixed decks. It requires NumPy and PyTorch.

## Run a dipole

Install with `python -m pip install .` in a Python 3.10+ environment. From the checkout, the following commands run the same antenna in the two input profiles. Use a new destination for each listing or omit `-o` for standard output.

```sh
nec-neo benchmarks/models/half.nec -o half.out
python -m necneo --dialect fixed-bz benchmarks/fixed/half.nec -o half-1981.out
make test-backend PY=python
```

```python
from pathlib import Path
from necneo import simulate

run = simulate(Path("benchmarks/models/half.nec").read_bytes())
result, = run.results
print(result.impedances[0])  # about 84.8163 + j48.0086 ohms
print(result.observations[0].pattern.total_db.max())  # about 2.18 dBi
```

The [backend guide](docs/backend.md) includes a dipole over lossy soil and a cylinder with two attached wires. See [wire conventions](docs/numerics.md), [Sommerfeld ground](docs/ground.md), [wire and patch coupling](docs/mixed.md), [networks](docs/networks.md) and [geometry derivatives](docs/gradients.md) for the implementation.

## Design an antenna in Python

The installed [`necneo.design` guide](docs/design.md) builds a multiband doublet, routes two feeder conductors to the shack, and calculates impedance and elevation patterns over soil. Share a point to make an electrical joint. Share a dimension to move two separate wires together. Set the physical terminals first, then choose numerical cuts with `mesh_for`.

Use `solve(..., mesh=mesh)` to keep those cuts through a sweep or a geometry optimization. Results retain PyTorch derivatives. To check sensitivity at fixed geometry, [subdivide and compare](docs/design.md#check-the-numerical-result-separately) with the installed package. The [wire API review](docs/wire-review.md) explains why automatic selection stays separate. The [design study](experiments/design/results.md) and [mesh experiment](experiments/meshing/README.md) run from a checkout.

## Compatibility status

Run **`make check-compatibility`** with the local reference archive to build a fresh wheel and check for regressions against `compatibility-dev6`. The [procedure and exceptions](compatibility/acceptance/check.md) explain what counts as a regression. Without the archive, use `make test-backend`.

The [dev12 replay](compatibility/acceptance/evidence/dev12/README.md) checks the shared scheduler, circuits, reports and saved systems against that baseline. Use the [card index](docs/cards.md) to find a mnemonic, supported options, limitations and the number of completed comparisons that exercised it.

[Phase 3](docs/phase3.md) runs **all ten NEC-2 manual examples** in both historical profiles. Saved systems, wire transforms and interior junctions are included, along with NEC2DX plot files. The [architecture review](docs/architecture-review.md#decisions-after-the-dev6-freeze) covers the [Python API](docs/backend.md#program-and-results), factor reuse, gradients and performance.

The development inventory has 138 joint passes out of 150. All 288 available model and reader pairs passed. Twelve inputs have a historical capacity or format guard in one reader. The 12 smoke decks and 192 seeded variants also passed in both profiles. Keep those overlapping suites separate.

**The 99% release target remains open.** The two [independent assessments](docs/qualification.md) passed 41/105 and 66/82 previously unseen public programs. After fixes, the same programs passed 102/105 and 78/82 with their original checkers. The [reviewed checkers](compatibility/acceptance/evidence/phase3/dev6/README.md) verified 104/105 and 80/82 on the same new reports. Those later results measure development progress. Each program gets one vote across its applicable readers. No personal antenna is counted.

The local tag `compatibility-dev6` pins the [compatibility baseline](compatibility/acceptance/evidence/phase3/dev6/spot/freeze.md). All five designs in a separate [spot check](compatibility/acceptance/evidence/phase3/dev6/spot/README.md) passed both profiles on the first attempt.

- Inspect the [model scorecard](compatibility/acceptance/evidence/phase3/inventory/scorecard.tsv), [comparison rules](compatibility/acceptance/criteria.md) and [replay commands](compatibility/acceptance/README.md). The historical references are the [1981 reconstruction](compatibility/printed/README.md) and [NEC2DX](compatibility/fortran/README.md).
- Try the standalone cases in [1981 fixed columns](compatibility/smoke/nec1981-smoke.zip) or [NEC2DX free fields](compatibility/smoke/nec2dx-smoke.zip). Both contain a checker and expected table. See the [fixed](compatibility/smoke/fixed.md) and [free](compatibility/smoke/README.md) instructions, or browse the [39 public inputs](compatibility/models/README.md).
- Review the [two-solver design](docs/solver-architecture-review.md), [package architecture](ARCHITECTURE.md), [roadmap](ROADMAP.md) and [evidence by requirement](compatibility/coverage/README.md). The [source and reference study](compatibility/README.md) records the earlier prototype, including its numerical differences.
- Try the [shared solver interface](docs/solver-interface.md) on an existing deck or a differentiable doublet. Both checkout methods complete the [113-case replay](experiments/solvers/README.md) and the overlapping [87-program capability audit](experiments/solvers/coverage.md). The latter covers wires, surfaces, networks, loads, ground, fields and saved systems. Use `make test-solvers` and `make test-solver-coverage` to reproduce these checks.
- Follow the [offline replay instructions](compatibility/reproduce.md) and [local Git workflow](compatibility/WORKTREES.md).
- The [NEC-2 through NEC-5 comparison](compatibility/validation/history.md) and [deferred physics log](compatibility/validation/log.md) keep physical validation separate from historical compatibility. Both installed input paths retain the NEC-2 calculation.
- The [wire equation study](experiments/galerkin/README.md) compares point and Galerkin testing, open ends and cylindrical interactions. It explains how total power can balance while passive bends still show an apparent surplus. Run `make test-galerkin` in a checkout.
- The [bend and junction study](experiments/bends/README.md) compares two conducting-surface calculations, including a doublet with an explicit feeder and a fan with two three-way joints. A [fixed-count mesh change](experiments/bends/transition.md) reduced the worst sampled power error by 84% while impedance moved by less than one part per million. Run `make test-bends` in a checkout.

## Earlier feasibility study

- The [eight-page research brief](research/brief.pdf) summarizes the results and decisions. The [offline research kit](research/nec-neo-study.zip) includes it with the study notes, decks, raw tables, small snapshots and three example reports. The only code in the kit is the standard-library report checker.
- [How fast is PyTorch compared with PyNEC?](research/speed.md) compares all 59 supported cases through currents and with patterns, plus seven 201-point sweeps.
- [PyTorch results and runnable examples](research/pytorch.md) show how to solve a deck, differentiate impedance matching and sweep 361 drive phases.
- [Research findings and open questions](research/findings.md) cover the decision and the most consequential counterexamples.
- [Backend architecture](ARCHITECTURE.md) describes the mathematical boundary, public API and implementation choices.
- The [compatibility roadmap](ROADMAP.md) supersedes the implementation priorities in the archived feasibility kit.
- [Measurements](research/measurements.md) summarize the [raw evidence](benchmarks/results/) and the [table index](research/evidence.md).
- [Benchmark catalogue](benchmarks/README.md) identifies the models, origins, conventions and files.
- The [standalone deck pack](benchmarks/nec-neo-decks.zip) has 64 core cases with 132 port checks, a two-execution job, six network cases and 14 problems from a [published height sweep](research/ground.md). Each comes in free and fixed format. The [portable report checker](experiments/check_reports.py) needs only Python for the 64 core cases. The [NBS supplement](benchmarks/nbs-688.zip) compares [six Yagis with range measurements](benchmarks/nbs/README.md).
- [Numerical methods](research/numerics.md), [compatibility](research/compatibility.md), [finite ground](research/ground.md), [performance](research/performance.md) and [differentiation](research/gradients.md) explain the experiments in detail.
- [Technical sources](research/sources.md) connect the literature and reference implementations to the engineering choices.
- [Reproduction guide](research/reproduce.md) covers dependencies, pinned instrumentation, test commands and limitations. The [clean replay](research/replay.md) checks reproducibility on this host.

## What the feasibility study verified

The [coverage table](research/compatibility.md#which-decks-run-through-which-path) maps all 92 jobs to the readers and solvers that handle them. The [test guide](research/reproduce.md#what-the-76-tests-cover) breaks down the 76 passing regression tests. The [evidence index](research/evidence.md) identifies the generator, row count and interpretation of all 65 CSV tables. The [clean replay](research/replay.md) covers the main study. The three additional timing studies have separate [run instructions](research/reproduce.md#additional-pytorch-timing-experiments).

## Start with familiar antennas

Try [a center-fed dipole in free space](benchmarks/models/half.nec), [an inverted V](benchmarks/models/inverted_v.nec) and the same horizontal wire above [perfect ground](benchmarks/models/horizontal_g1.nec), [simple finite ground](benchmarks/models/horizontal_g0.nec) and [Sommerfeld–Norton ground](benchmarks/models/horizontal_g2.nec). The [catalogue](benchmarks/README.md) gives the expected results. No personal antenna or private numerical result contributed to the reported validation.

## What worked

| Question | Result on this machine |
| --- | --- |
| Can the NEC wire basis be expressed as tensors? | Yes. NumPy and PyTorch each passed all four numerical targets on 59 of 64 cases. The other five require Sommerfeld–Norton ground. |
| Do these results hold beyond the development set? | All [192 subsequent variations](benchmarks/results/challenge.csv) across 12 familiar families met the same thresholds in NumPy and in the [PyTorch backend with selective acceleration](benchmarks/results/torch_parity.csv). The same PyNEC reference was used throughout. |
| Does a complete input file lead to a readable result? | A limited parser and writer produced selected sections for 132 reports with each solver. Our scanner read them. An additional [C++ formatting comparison](research/compatibility.md) matched 68/68 source rows byte for byte and 225,359/225,360 total gains numerically. With identical unrounded values, the prototype matched 458,988 GNU Fortran numeric rows byte for byte in the matching print style. The [subsequent reader checks](compatibility/README.md#external-readers) use the new ordered writer. |
| Can the legacy and experimental methods share a core? | Yes. Geometry, sparse basis, field projection and linear algebra are reusable. Replacing historical quadrature changes the matrix enough to fail strict parity. |
| Which backend wins on familiar examples? | PyNEC won 55 of 59 through currents. With full patterns, PyTorch won 55 of 59. Those counts use up to four PyTorch threads and the optional assembly operator. With one thread per side PyTorch won 2 and 36 respectively. |
| How fast is PyTorch on larger jobs? | An irregular 1,024-segment array through currents took 397 ms in PyNEC. Single-thread PyTorch took 1,285 ms with tensors alone and 167 ms with the operator. With four threads those times fell to 649 and 52 ms. A 21-segment dipole favored PyNEC. |
| Do frequency sweeps benefit? | On a horizontal dipole over simple soil, 201 points took 163 ms on one PyNEC frequency card and 44 ms with four-thread PyTorch reusing equal segment separations. The inverted V favored PyNEC, 114 ms to 330 ms. |
| Can we skip unchanged electromagnetic interactions? | On a public 1,025-segment reflector with a separate 41-segment driver over soil, five positions including setup took 1.09 s through currents versus 4.86 s in PyNEC and 3.87 s for full LAPACK solves. This separate experiment used an instrumented reference engine. |
| Does the approach transfer to networks? | The [NEC manual log-periodic](benchmarks/networks/free/manual5.nec) and five two-port variations matched PyNEC. Including setup, 101 changes to the terminating resistor took 4.24 ms in PyTorch with the operator versus 47.81 ms with a reused PyNEC context. |
| Do the derivatives work? | On 87 original checks the largest relative discrepancy against centered differences at a relative step of 1e-5 was 4.76e-6. The extension also passed 58 derivative comparisons. The derivative ceased to predict changes across a historical approximation cutoff. Training on 11 frequencies improved a Yagi’s minimum realized gain from −4.60 to +5.27 dBi over a 101-frequency check. |

The [NBS Yagi comparison](benchmarks/nbs/README.md) provides a separate check against physical measurements. The six nominal gain differences average 0.27 dB in absolute value. One three-element beam was 16° wider than measured. This is why the suite retains pattern shapes alongside gain.

The feasibility study used PyNEC 2.4.1, historical manuals and W4RNL tables. The [new Fortran study](compatibility/fortran/README.md) uses separately built historical sources. GPU performance remains unmeasured.

## Compare another solver

The earlier PyNEC archive contains only decks, numeric checks and provenance. For the current Fortran target use the [NEC2DX smoke kit](compatibility/smoke/README.md). Keep the standalone checker beside the ZIP. To check the corresponding reports from any batch solver that emits the expected input and pattern sections, run this from the workspace root.

```sh
python3 experiments/check_reports.py benchmarks/nec-neo-decks.zip /path/to/reports half phased
```

The command reads `half.out` and `phased.out`. Omit the names to check all 64 core reports. See [the full instructions](research/reproduce.md) for fixed-column input and expected output.

## Reproduce the earlier PyNEC-oriented dipole prototype

From the workspace root, use CPU PyTorch and NumPy. This version runs without building the extension. After `make .build/fused.so`, change `accelerate` to `True` for the accelerated version.

```python
from experiments.reference.deck import parse
from experiments.reference.models import MODELS
from experiments.tensor.torch_op import cpu_plan

model = parse((MODELS / "half.nec").read_text(), "free")
p = cpu_plan(model, accelerate=False)
matrix, rhs, coefficients, (a, b, c) = p.solve(order="legacy")
current = a + c
feed = p.feeds[0]
print((p.voltage[feed] / current[feed]).item())  # about 84.82037 + 48.02248j ohms
```

The example runs independently of PyNEC. The NumPy control uses `from experiments.tensor.wire import Plan` and `p = Plan(model)`. The parser accepts the specific single-job deck subset used here. Geometry uses metres, `Model.f` uses MHz and the optional `geometry(frequency=...)` override uses Hz. See [units and scope](research/numerics.md).

```sh
make test-core    # NumPy-only regression suite using frozen arrays
make test-torch   # exercise the optional CPU operator and its derivatives
make test         # adds Torch, SciPy, a C++ compiler with OpenMP and archived evidence checks
make test-probe   # requires the exact instrumented PyNEC build
make test-formats # requires the pinned GNU Fortran runtime
make report       # regenerate the digest and the deck inventory from saved data
```

Use [the reproduction guide](research/reproduce.md) before running `make all`. It writes fresh measurements into the current tree. The runnable research code refers to upstream algorithms and constants. Review [provenance](research/sources.md) before distributing a product derived from it.
