# Two solvers, one measurement contract

This review records an earlier development build. See the [current solver interface](solver-interface.md) and [decision on the default](galerkin.md) for current behavior.

**Keep the antenna, the excitation and the requested measurements independent of the numerical method.** Put both methods in the installable backend. Choose the method when asking for a calculation. Keep mesh selection, parameter fitting and physical validation separate from each solve.

This review took place in two steps. [Development build 12](../compatibility/acceptance/evidence/dev12/README.md) settled state ownership and corrected two Galerkin inconsistencies. [The first release candidate](../CHANGELOG.md) moved the numerical code into `antsolve.solvers`, made mesh selection explicit in `antsolve.design` and exposed both methods to installed callers. NEC-2 was still the default in that build.

## Follow a voltage source

A deck says `EX 0 1 11 0 1`. A Python design puts a one-volt rise between two points. Either can describe the same driven part of a dipole.

1. The [interpreter](../antsolve/program.py) resolves the tag and segment in the geometry after `GE`. The [physical adapter](../antsolve/solvers/design.py) takes the same endpoints directly. The span has an orientation, a radius and a length. Passive metal continues on either side.
2. The [sampling rule](../antsolve/solvers/problem.py) distinguishes the span being driven, the places where results are requested and the internal pieces used for the equation. A split into three equal pieces applies a third of a volt to each. The corresponding feed current is the mean of the three port currents. This preserves the work of the sources. A current requested at the center of the original segment is a separate measurement.
3. The method prepares the structure at a frequency, solves for the drive and evaluates fields. NEC-2 tests the wire equation at selected points. Galerkin tests it over intervals. Each method owns its coefficients and their projection to physical currents and fields. The [alternative basis test](../tests/test_solver_basis.py) solves a 20-unknown problem and returns 21 requested wire samples. Neither caller has to infer the size of the linear system.
4. [Deck results](../antsolve/results.py) retain host arrays for the requested outputs. The [writer](../antsolve/writer.py) formats these without another solve. A [design solution](../antsolve/design/solver.py) binds the geometry, drive, tensors and field evaluation together so a new direction or a gradient can use the original computation.

This is why the API has two ways in. A deck preserves numbering, control flow, report order and file effects. A physical design preserves identity at joints, live dimensions and a fixed connection graph. In particular, model a radiating two-wire line as two conductors. A `TL` card describes a network relation and does not introduce those conductors into space.

## What belongs where

| Decision | Owner | How the boundary is checked |
| --- | --- | --- |
| Which solver and which internal cuts | [Solver API](../antsolve/solvers/api.py) | Matching [signatures and return types](../tests/test_solver_architecture.py) for both methods |
| Which drives, fields and restarts belong to an action | [Deck scheduler](../antsolve/backend.py) | Counts of preparations, solves and saves in [schedule tests](../tests/test_solver_schedule.py) |
| How to evaluate each wire, surface and coupling term | [Numerical implementation](../antsolve/solvers/kernels.py) | [Independent integrals](../experiments/solvers/radii.md) and [surface comparisons](../experiments/solvers/surfaces.md) |
| Floating terminal voltages, loss and network reporting | [Circuit calculation](../antsolve/networks.py) | [Bare antenna drives and an independent termination](../tests/test_solver_termination.py) |
| Choices about stability, budget and warnings | [Mesh study](../antsolve/design/selection.py) | [Checks on other cuts](meshing.md#challenge-the-result-on-unused-cuts) |
| Shapes, units and power accounting | [Solution and diagnostics](../antsolve/design/diagnostics.py) | [Cross-method measurement tests](../tests/test_solver_measurements.py) |

`antsolve.design.solve` and the default mesh study bind the same `NEC2().solve`. The validated historical path still batches unloaded designs in free space or over homogeneous soil. Other cases prepare each frequency with the chosen method. Validation of the live layout, radio frequencies, requested sampling and limit of 4,096 internal wire intervals precedes this choice. The limit applies to the shared wire representation. Dense memory use can become impractical much earlier.

The [dependency tests](../tests/test_architecture.py) permit the public design entry points to select a method. The layout, cuts, measurements and low-level kernels remain independent of that selection. Production code imports no experiments or reference programs. The checkout studies use the installed numerics.

## Reuse without changing the answer

The scheduler retains a prepared operator when the structure and numerical controls match. Changing only the observation reuses the driven response. Changing the drive reuses the factors. Combined `NT` and `TL` jobs solve the floating terminal voltages from the terminal admittance. The final driven wire currents and the circuit currents must add to zero at floating terminals. This check uses currents recovered from the actual wire solution.

A `WG` action retains what the corresponding `GF` needs. Native saves need the assembled matrix, so the historical path requests it only when it will write a save. Repeated saves can share immutable bytes. Streaming execution can release an old file after its final reader, while a collected `Run` keeps its own saves. Checkpoint methods validate method, file version, frequency, cuts, geometry and effective numerical controls. The details are in the [save rules](../experiments/solvers/checkpoints.md#what-gets-reused).

[Extension](../antsolve/solvers/extension.py) reuses the unaffected block of the matrix and updates the changed rows and columns. Adding wire can change a basis function, a kernel mask or an existing contact. In Galerkin each wire pair has its own quadrature. Only wire tests of patch fields still depend on the common receiver grid. A change to that grid triggers a fresh solve.

* On the [offset pair](../tests/test_solver_extension.py), adding a very slender wire once changed the receiving panels enough for a restart to miss the fresh calculation by 14.55 Ω. The current solver retains the 14 original equations, factors only the three-equation addition and matches the fresh solve.
* In [manual example 10](../experiments/integration/paths.md#isolate-the-ground-term), adding a monopole to six radials over Sommerfeld ground gives the same feed impedance to within 10⁻⁹ Ω whether the radials were saved first or the entire antenna was assembled together.
* The original NEC-2 adapter follows the historical restart conventions, including the effective `EK` and `KH` settings. A finite-ground wire end saved with `GE 1` can be reopened on a continuation. [New contacts](../tests/test_solver_reopened_ground.py) still need a valid ground declaration.

**Regenerate Galerkin versions 1 and 2 with `WG`.** [Version 3](../experiments/solvers/checkpoints.md) identifies the analytical calculation and also accepts files from its preview. Native NEC-2 and version 1 refined NEC-2 saves keep their formats.

## Optimizing geometry

The [five-parameter Yagi](../examples/optimize_yagi.py) is the shortest path to a working optimizer. It varies three element lengths and two gaps inside smooth bounds. It checks the fitted design on other cuts with each method. The [tests](../tests/test_yagi_optimizer.py) compare each PyTorch gradient with a centered perturbation and independently compute the accepted fraction of available power from the input impedance.

The [loaded dipole study](../experiments/solvers/study.py) also exercises mesh selection and transfer between methods. Start with a half-metre dipole and a fixed 7.5 Ω resistor in series with the source on the driven span. Request at most 2.5% change in complex impedance and linear gain at three frequencies and two directions. Spend up to ten solves and 72 segments per mesh. Recreate the component on the live terminals each time a dimension changes.

| Method | Mesh chosen | Solves | Largest observed change | Tuned length |
| --- | ---: | ---: | ---: | ---: |
| NEC-2 | 36 | 10 | 4.582%, unresolved | 471.314 mm |
| Galerkin | 9 | 4 | 1.285%, met | 471.662 mm |

The study intentionally continued after the NEC-2 warning. Each method used 30 Adam updates on its selected mesh to minimize reflected power at 299.792458 MHz on a 50 Ω line. Neither method saw the check mesh of 21 pieces on one arm, 23 on the other and three across the drive. Here is the fraction of incident power reflected on that mesh, taken from the [recorded results](../compatibility/acceptance/evidence/dev12/study.json).

| Evaluation | Initial 500 mm | NEC-2 choice | Galerkin choice |
| --- | ---: | ---: | ---: |
| NEC-2 | 18.156% | 4.708% | 4.717% |
| Galerkin | 18.814% | 4.982% | 4.995% |

Both methods slightly favor the shorter antenna on this check. An independent deck with three one-third-volt drives gives `3 / sum(I) + 7.5` Ω, within 6 × 10⁻¹² Ω of each designed input. For each method at its own chosen length the power residual was +1.273% for NEC-2 and +0.000732% for Galerkin. This separation of checks is useful. It tells us whether a result transfers between representations, how much a fixed mesh influenced the optimizer, and whether the radiated power plus losses account for the accepted power.

## Cost of derivatives

The [resource comparison](../experiments/solvers/resources.py) evaluates the same scalar objective and its gradient in reverse and forward mode. Each entry gives **peak MiB / CPU seconds per value and gradient**. One numerical thread ran in a fresh Linux process. Memory includes imports and warm-up. CPU time is the mean of two subsequent evaluations. [Recorded runs](../experiments/solvers/resources.jsonl) · [Earlier field rule](../compatibility/acceptance/evidence/dev12/resources.jsonl)

| Layout | Reverse mode | Forward Jacobian |
| --- | ---: | ---: |
| Dipole, 21 segments | 277 / 0.024 | 319 / 0.087 |
| Yagi, 63 segments | 297 / 0.033 | 365 / 0.195 |
| Doublet over soil, 49 segments, three frequencies | 578 / 0.467 | 389 / 1.916 |

The largest absolute difference between corresponding derivative components was 6 × 10⁻¹³. Reverse mode was fastest on these designs. For the doublet, `torch.func.jacfwd` used less memory. [Large Sommerfeld calculations](../experiments/integration/paths.md#a-gradient-over-soil) have a separate memory trade-off. Reverse mode recomputes the fields of small blocks when it needs their derivatives.

## What remains open

In the [offset-wire test](../experiments/solvers/radii.md#equal-radii-and-gradient-tracking), the earlier receiver quadrature gave 3.656 − j309.939 Ω with and without gradient tracking. Both results missed an 8 Ω change at fixed segmentation. The [analytical calculation](../experiments/integration/paths.md) recovers 4.037 − j318.202 Ω and agrees with the independent derivative. A forward and backward calculation can agree perfectly about an inaccurate integral.

The [local power tests](../experiments/solvers/validation/README.md#power-at-both-ends-of-a-feed-line) on an explicit two-wire feeder find the same large error by integrating exterior fields and by testing restricted intervals of the wires. Moving cuts toward the bends and drive helped on the asymmetric doublet. Mesh selection stays separate from the solver. The [remaining validation work](galerkin.md) includes reciprocity across radius steps with `EK` and the independent refinement of patch attachments.

For a future numerical change, freeze the metal and the feed, vary quadrature order first, then change the mesh independently. Compare both the values and their derivatives. Check energy globally and near the actual joint, and compare with measured observables such as [Yagi gain and beamwidth](validation.md#how-close-is-the-prediction-to-a-real-antenna). Keep the [historical comparison](qualification.md) separate throughout.
