# Two solvers, one measurement contract

**Keep the antenna, the excitation and the requested measurements independent of the numerical method.** Put both methods in the installable backend. Choose the method when asking for a calculation. Keep mesh selection, parameter fitting and physical validation separate from each solve.

This review took place in two steps. [Development build 12](../compatibility/acceptance/evidence/dev12/README.md) settled state ownership and corrected two Galerkin inconsistencies. [The release candidate](../CHANGELOG.md) moved the numerical code into `necneo.solvers`, made mesh selection explicit in `necneo.design` and exposed both methods to installed callers. NEC-2 remains the default.

## Follow a voltage source

A deck says `EX 0 1 11 0 1`. A Python design puts a one-volt rise between two points. Either can describe the same driven part of a dipole.

1. The [interpreter](../necneo/program.py) resolves the tag and segment in the geometry after `GE`. The [physical adapter](../necneo/solvers/design.py) takes the same endpoints directly. The span has an orientation, a radius and a length. Passive metal continues on either side.
2. The [sampling rule](../necneo/solvers/problem.py) distinguishes the span being driven, the places where results are requested and the internal pieces used for the equation. A split into three equal pieces applies a third of a volt to each. The corresponding feed current is the mean of the three port currents. This preserves the work of the sources. A current requested at the center of the original segment is a separate measurement.
3. The method prepares the structure at a frequency, solves for the drive and evaluates fields. NEC-2 tests the wire equation at selected points. Galerkin tests it over intervals. Each method owns its coefficients and their projection to physical currents and fields. The [alternative basis test](../tests/test_solver_basis.py) solves a 20-unknown problem and returns 21 requested wire samples. Neither caller has to infer the size of the linear system.
4. [Deck results](../necneo/results.py) retain host arrays for the requested outputs. The [writer](../necneo/writer.py) formats these without another solve. A [design solution](../necneo/design/solver.py) binds the geometry, drive, tensors and field evaluation together so a new direction or a gradient can use the original computation.

This is why the API has two ways in. A deck preserves numbering, control flow, report order and file effects. A physical design preserves identity at joints, live dimensions and a fixed connection graph. In particular, model a radiating two-wire line as two conductors. A `TL` card describes a network relation and does not introduce those conductors into space.

## What belongs where

| Decision | Owner | How the boundary is checked |
| --- | --- | --- |
| Which solver and which internal cuts | [Solver API](../necneo/solvers/api.py) | Matching [signatures and return types](../tests/test_solver_architecture.py) for both methods |
| Which drives, fields and restarts belong to an action | [Deck scheduler](../necneo/backend.py) | Counts of preparations, solves and saves in [schedule tests](../tests/test_solver_schedule.py) |
| How to evaluate each wire, surface and coupling term | [Numerical implementation](../necneo/solvers/kernels.py) | [Independent integrals](../experiments/solvers/radii.md) and [surface comparisons](../experiments/solvers/surfaces.md) |
| Floating terminal voltages, loss and network reporting | [Circuit calculation](../necneo/networks.py) | [Bare antenna drives and an independent termination](../tests/test_solver_termination.py) |
| Choices about stability, budget and warnings | [Mesh study](../necneo/design/selection.py) | [Checks on other cuts](meshing.md#challenge-the-result-on-unused-cuts) |
| Shapes, units and power accounting | [Solution and diagnostics](../necneo/design/diagnostics.py) | [Cross-method measurement tests](../tests/test_solver_measurements.py) |

`necneo.design.solve` and the default mesh study bind the same `NEC2().solve`. The validated historical path still batches unloaded designs in free space or over homogeneous soil. Other cases prepare each frequency with the chosen method. Validation of the live layout, radio frequencies, requested sampling and limit of 4,096 internal wire intervals precedes this choice. The limit applies to the shared wire representation. Dense memory use can become impractical much earlier.

The [dependency tests](../tests/test_architecture.py) permit the public design entry points to select a method. The layout, cuts, measurements and low-level kernels remain independent of that selection. Production code imports no experiments or reference programs. The checkout studies use the installed numerics.

## Reuse without changing the answer

The scheduler retains a prepared operator when the structure and numerical controls match. Changing only the observation reuses the driven response. Changing the drive reuses the factors. Combined `NT` and `TL` jobs solve the floating terminal voltages from the terminal admittance. The final driven wire currents and the circuit currents must add to zero at floating terminals. This check uses currents recovered from the actual wire solution.

A `WG` action retains what the corresponding `GF` needs. Native saves need the assembled matrix, so the historical path requests it only when it will write a save. Repeated saves can share immutable bytes. Streaming execution can release an old file after its final reader, while a collected `Run` keeps its own saves. Checkpoint methods validate method, file version, frequency, cuts, geometry and effective numerical controls. The details are in the [save rules](../experiments/solvers/checkpoints.md#what-gets-reused).

Adding wire can change existing equations even if their endpoints stay fixed. In particular, a new length scale can change the integration panels used on saved wires. [Extension](../necneo/solvers/extension.py) reuses only the unaffected block and accounts for the changed rows and columns, or factors the full system again. A kernel change can also invalidate reuse.

* On seven deliberately sensitive Galerkin restarts, a direct solve previously differed by up to 14.55 Ω from the continued solution. The largest difference after correcting the [panel comparison](../tests/test_solver_extension.py) was below 10⁻⁹ Ω.
* In manual example 10 a monopole is added to six radials over Sommerfeld ground. At the original resolution the Galerkin restart differed from fresh assembly by 0.002793 Ω before the correction and 1.4 × 10⁻¹³ Ω afterward. With two pieces per interval the differences were 0.001217 Ω and 5.6 × 10⁻¹³ Ω.
* The original NEC-2 adapter follows the historical restart conventions, including the effective `EK` and `KH` settings. A finite-ground wire end saved with `GE 1` can be reopened on a continuation. [New contacts](../tests/test_solver_reopened_ground.py) still need a valid ground declaration.

**Regenerate version 1 Galerkin saves with `WG`.** A retained factor must describe the same numerical equation as the new blocks. Galerkin uses version 2. Native NEC-2 and version 1 refined NEC-2 saves keep their formats.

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

The [resource comparison](../experiments/solvers/resources.py) evaluated the same Galerkin objectives and gradients three ways. Each entry gives **peak MiB / CPU seconds per value and gradient**. Each worker used one numerical thread in a fresh Linux process with Python 3.12 and CPU PyTorch. Memory includes imports and warm-up. CPU time is the mean of two subsequent evaluations. These are [local measurements](../compatibility/acceptance/evidence/dev12/resources.jsonl).

| Layout | Reverse mode | Forward Jacobian | Recompute field tiles in reverse |
| --- | ---: | ---: | ---: |
| Dipole, 21 segments | 332 / 0.053 | 369 / 0.071 | 377 / 0.062 |
| Yagi, 63 segments | 627 / 0.279 | 467 / 0.743 | 424 / 0.476 |
| Doublet over soil, 49 segments, three frequencies | 2,201 / 1.549 | 474 / 4.388 | 559 / 3.259 |

The gradients agree within 8 × 10⁻¹¹ in these runs. Reverse mode was fastest. For a few live dimensions, `torch.func.jacfwd` can save memory. The field recomputation experiment above uses checkpoint hooks that can interfere with `torch.func`. The [analytical integration option](../experiments/integration/paths.md) takes a different approach for large Sommerfeld jobs. It recomputes a block of wire interactions when its derivative is needed, using PyTorch vector–Jacobian products. The caller can still use forward or reverse differentiation.

## What remains open

The [offset parallel wires](../experiments/solvers/radii.md#equal-radii-and-gradient-tracking) expose a limitation that a small residual can hide. Two 14 m wires of radius 1 mm are 10 mm apart and shifted by 0.75 m, with seven intervals each at 7.1 MHz. Previously, merely enabling gradients changed the impedance by 0.978 Ω. Both paths now use the same reciprocal averaging for the reduced kernel. At the default integration order the two paths agree at 3.656 − j309.939 Ω. Increasing receiver quadrature order while keeping every cut fixed moves the reactance to −318.202 Ω. The two directional evaluations agreeing with each other is a weaker test than convergence of the integral.

The [follow-up study](../experiments/integration/paths.md) tests `Galerkin(integration="edges")` against independent integrals. It recovers the slope of the close wire pair. Local power balance in the two-wire feeder remains open.

For a future numerical change, freeze the metal and the feed, vary quadrature order first, then change the mesh independently. Compare both the values and their derivatives. Check energy globally and near the actual joint, and compare with measured observables such as [Yagi gain and beamwidth](validation.md#how-close-is-the-prediction-to-a-real-antenna). Keep the [historical comparison](qualification.md) separate throughout.
