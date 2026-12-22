# Research studies

For measured performance, start with [NEC-2, OpenNEC and Antsolve
against measurements](accuracy.md). For the physics, [How Antsolve models an
antenna](how-it-works.md) uses a doublet with a two-wire feeder to show
how the method of moments works and where the wire approximation breaks down.

[Published measurements](../research/validation/README.md) compare
predictions with dipoles on a range, a loaded loop, a 40 metre
vertical and monopoles over finite screens. Two Cambridge studies
help isolate insulation and common-mode conversion. The [source
review](../research/validation/sources.md) lists other experiments
and the missing details that affect their use.

The [insulated doublet](insulated-doublet.md) puts a jacket on both arms
and the whole feeder. The [numerical checks](../experiments/sleeve/README.md)
compare the wall response with an independent volume calculation and
trace a near-resonance error to two competing effects in the insulation.

The [coated dipole study](coated-dipole.md) follows the charge at
the tips and separates the calculated loading from an unresolved
measurement discrepancy. The [research record](../experiments/lab/README.md)
also covers insulated pairs, finite disks, local field checks, measured
feeders and low-frequency dielectric response.

The [site and dipole study](../experiments/field/README.md) tests how
much power reaches the soil, what a wall beside a ladder line changes
and how insulation affects two rods driven across a physical gap.
Try the [site models](feeder-site.md) or [insulated dipole](insulation.md).

The [antenna assembly study](../experiments/assembly/README.md) moves
a metal support beside a ladder line and places two lossy blocks between
a dipole and a reflector. It checks the predicted impedance changes,
their derivatives and where the power goes. The [Python guide](assemblies.md)
shows how to build and solve the models.

The [coupled surface study](../experiments/joint/README.md) uses the
installed Antsolve backend to [place a dielectric](dielectrics.md) and
checks its prediction with a separate volume calculation. It also tests
metal, solid and field operators individually.

The [physics experiments](../experiments/physics/README.md) test wires,
conducting surfaces, dielectrics and soil. Start with the
[dipole, reflector and dielectric cube](../experiments/physics/joint/README.md)
to see all three objects respond to one another. The original
[research proposals](../research/physics/README.md) preserve the derivations
and the accuracy targets chosen before the experiments.

## Earlier feasibility study

For the installed backend, start with the [current solver comparison](galerkin.md) and the [Antsolve validation record](../experiments/solvers/default/README.md). The prototype measurements below predate the default solver.

- The [eight-page research brief](../research/brief.pdf) summarizes the results and decisions. The [offline research kit](../research/antsolve-study.zip) includes it with the study notes, decks, raw tables, small snapshots and three example reports. The only code in the kit is the standard-library report checker.
- [How fast is PyTorch compared with PyNEC?](../research/speed.md) compares all 59 supported cases through currents and with patterns, plus seven 201-point sweeps.
- [PyTorch results and runnable examples](../research/pytorch.md) show how to solve a deck, differentiate impedance matching and sweep 361 drive phases.
- [Research findings and open questions](../research/findings.md) cover the decision and the most consequential counterexamples.
- [Backend architecture](../ARCHITECTURE.md) describes the mathematical boundary, public API and implementation choices.
- The [compatibility roadmap](../ROADMAP.md) supersedes the implementation priorities in the archived feasibility kit.
- [Measurements](../research/measurements.md) summarize the [raw evidence](../benchmarks/results/) and the [table index](../research/evidence.md).
- [Benchmark catalogue](../benchmarks/README.md) identifies the models, origins, conventions and files.
- The [standalone deck pack](../benchmarks/antsolve-decks.zip) has 64 core cases with 132 port checks, a two-execution job, six network cases and 14 problems from a [published height sweep](../research/ground.md). Each comes in free and fixed format. The [portable report checker](../experiments/check_reports.py) needs only Python for the 64 core cases. The [NBS supplement](../benchmarks/nbs-688.zip) compares [six Yagis with range measurements](../benchmarks/nbs/README.md).
- [Numerical methods](../research/numerics.md), [compatibility](../research/compatibility.md), [finite ground](../research/ground.md), [performance](../research/performance.md) and [differentiation](../research/gradients.md) explain the experiments in detail.
- [Technical sources](../research/sources.md) connect the literature and reference implementations to the engineering choices.
- [Reproduction guide](../research/reproduce.md) covers dependencies, pinned instrumentation, test commands and limitations. The [clean replay](../research/replay.md) checks reproducibility on this host.

## What the feasibility study verified

The [coverage table](../research/compatibility.md#which-decks-run-through-which-path) maps all 92 jobs to the readers and solvers that handle them. The [test guide](../research/reproduce.md#what-the-76-tests-cover) breaks down the 76 passing regression tests. The [evidence index](../research/evidence.md) identifies the generator, row count and interpretation of all 65 CSV tables. The [clean replay](../research/replay.md) covers the main study. The three additional timing studies have separate [run instructions](../research/reproduce.md#additional-pytorch-timing-experiments).

## Start with familiar antennas

Try [a center-fed dipole in free space](../benchmarks/models/half.nec), [an inverted V](../benchmarks/models/inverted_v.nec) and the same horizontal wire above [perfect ground](../benchmarks/models/horizontal_g1.nec), [simple finite ground](../benchmarks/models/horizontal_g0.nec) and [Sommerfeld–Norton ground](../benchmarks/models/horizontal_g2.nec). The [catalogue](../benchmarks/README.md) gives the expected results. No personal antenna or private numerical result contributed to the reported validation.

## What worked

| Question | Result on this machine |
| --- | --- |
| Can the NEC wire basis be expressed as tensors? | Yes. NumPy and PyTorch each passed all four numerical targets on 59 of 64 cases. The other five require Sommerfeld–Norton ground. |
| Do these results hold beyond the development set? | All [192 subsequent variations](../benchmarks/results/challenge.csv) across 12 familiar families met the same thresholds in NumPy and in the [PyTorch backend with selective acceleration](../benchmarks/results/torch_parity.csv). The same PyNEC reference was used throughout. |
| Does a complete input file lead to a readable result? | A limited parser and writer produced selected sections for 132 reports with each solver. Our scanner read them. An additional [C++ formatting comparison](../research/compatibility.md) matched 68/68 source rows byte for byte and 225,359/225,360 total gains numerically. With identical unrounded values, the prototype matched 458,988 GNU Fortran numeric rows byte for byte in the matching print style. The [subsequent reader checks](../compatibility/README.md#external-readers) use the new ordered writer. |
| Can the legacy and experimental methods share a core? | Yes. Geometry, sparse basis, field projection and linear algebra are reusable. Replacing historical quadrature changes the matrix enough to fail strict parity. |
| Which backend wins on familiar examples? | PyNEC won 55 of 59 through currents. With full patterns, PyTorch won 55 of 59. Those counts use up to four PyTorch threads and the optional assembly operator. With one thread per side PyTorch won 2 and 36 respectively. |
| How fast is PyTorch on larger jobs? | An irregular 1,024-segment array through currents took 397 ms in PyNEC. Single-thread PyTorch took 1,285 ms with tensors alone and 167 ms with the operator. With four threads those times fell to 649 and 52 ms. A 21-segment dipole favored PyNEC. |
| Do frequency sweeps benefit? | On a horizontal dipole over simple soil, 201 points took 163 ms on one PyNEC frequency card and 44 ms with four-thread PyTorch reusing equal segment separations. The inverted V favored PyNEC, 114 ms to 330 ms. |
| Can we skip unchanged electromagnetic interactions? | On a public 1,025-segment reflector with a separate 41-segment driver over soil, five positions including setup took 1.09 s through currents versus 4.86 s in PyNEC and 3.87 s for full LAPACK solves. This separate experiment used an instrumented reference engine. |
| Does the approach transfer to networks? | The [NEC manual log-periodic](../benchmarks/networks/free/manual5.nec) and five two-port variations matched PyNEC. Including setup, 101 changes to the terminating resistor took 4.24 ms in PyTorch with the operator versus 47.81 ms with a reused PyNEC context. |
| Do the derivatives work? | On 87 original checks the largest relative discrepancy against centered differences at a relative step of 1e-5 was 4.76e-6. The extension also passed 58 derivative comparisons. The derivative ceased to predict changes across a historical approximation cutoff. Training on 11 frequencies improved a Yagi’s minimum realized gain from −4.60 to +5.27 dBi over a 101-frequency check. |

The [NBS Yagi comparison](../benchmarks/nbs/README.md) provides a separate check against physical measurements. The six nominal gain differences average 0.27 dB in absolute value. One three-element beam was 16° wider than measured. This is why the suite retains pattern shapes alongside gain.

The feasibility study used PyNEC 2.4.1, historical manuals and W4RNL tables. The [new Fortran study](../compatibility/fortran/README.md) uses separately built historical sources. GPU performance remains unmeasured.

## Compare another solver

The earlier PyNEC archive contains only decks, numeric checks and provenance. For the current Fortran target use the [NEC2DX smoke kit](../compatibility/smoke/README.md). Keep the standalone checker beside the ZIP. To check the corresponding reports from any batch solver that emits the expected input and pattern sections, run this from the workspace root.

```sh
python3 experiments/check_reports.py benchmarks/antsolve-decks.zip /path/to/reports half phased
```

The command reads `half.out` and `phased.out`. Omit the names to check all 64 core reports. See [the full instructions](../research/reproduce.md) for fixed-column input and expected output.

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

The example runs independently of PyNEC. The NumPy control uses `from experiments.tensor.wire import Plan` and `p = Plan(model)`. The parser accepts the specific single-job deck subset used here. Geometry uses metres, `Model.f` uses MHz and the optional `geometry(frequency=...)` override uses Hz. See [units and scope](../research/numerics.md).

```sh
make test-core    # NumPy-only regression suite using frozen arrays
make test-torch   # exercise the optional CPU operator and its derivatives
make test         # adds Torch, SciPy, a C++ compiler with OpenMP and archived evidence checks
make test-probe   # requires the exact instrumented PyNEC build
make test-formats # requires the pinned GNU Fortran runtime
make report       # regenerate the digest and the deck inventory from saved data
```

Use [the reproduction guide](../research/reproduce.md) before running `make all`. It writes fresh measurements into the current tree. The runnable research code refers to upstream algorithms and constants. Review [provenance](../research/sources.md) before distributing a product derived from it.
