# Backend architecture review

This review records an earlier development build. See the [current solver interface](solver-interface.md) and [decision on the default](galerkin.md) for current behavior.

This review records the decisions after the dev6 freeze. For the installed method selector, loaded designs, mesh studies and saved systems, continue to the [two-solver review](solver-architecture-review.md).

**Keep a single PyTorch backend.** An ordered NEC program is the public unit of work for historical decks. A [physical layout and mesh](design.md) define an ordinary wire design in Python. Keep the in-memory API for analysis and the iterator for large schedules. Neither the reference executables nor the validation package participate in a production solve. The [architecture](../ARCHITECTURE.md) specifies current responsibilities. This review describes what we changed and why.

## Decisions after the dev6 freeze

Keep the six deck entry points. The three independent reviews found two changes worth making now. The dev7 build fixes accidental use of the caller’s default PyTorch device during ground and saved-system work. Its package description includes an example that runs without a checkout. Neither change alters the NEC-2 equations.

| Area | Decision | Evidence |
| --- | --- | --- |
| [Project and distribution](review-api.md#package-boundary) | Keep `antsolve` independent of experiments, validators and native binaries. Keep the checkout layout. | The dev7 wheel contained 57 Python modules. Its standalone dipole worked with just the runtime dependencies. |
| [Public API](review-api.md) | Use one ordered program for complete runs, streamed actions and resolved tensor plans. Keep output lazy. File jobs must finish rendering before declaring success. | A wire tag accepted by the solver can overflow a report column. The file adapter caught this before publishing any products. |
| [Systems and reuse](review-numerics.md) | Reuse factors and solutions within one execution. Keep external grids and saved operators bound to that execution. | All 282 scheduled actions agreed with fresh solves. Two otherwise identical continuations produced impedances 9 Ω apart because one saved system contained a load. |
| [Geometry optimization](review-tensors.md#keep-currents-with-their-geometry) | Keep the differentiable path for fixed topology. Build geometry, solve and project together on every step. | Mixing tuned currents with the initial Yagi geometry silently gave 6.345 dBi in place of 9.032 dBi. |
| [Performance](review-tensors.md#a-measured-design-step) | Keep eager, double-precision CPU PyTorch. Profile assembly and backward before proposing a native kernel. Keep checkpointing experimental. | The forward dense solve took under 1% of the time in each of four measured design steps. Checkpointing cut peak memory by 41% on a 380-segment Yagi and increased it slightly on a 149-segment Yagi. |

**Bind each design result to its geometry, excitation and coefficients.** A shape check cannot catch the Yagi error. The [physical wire prototype](#decisions-from-the-physical-wire-prototype) led to the installed `antsolve.design.Solution` in dev8. The interpreter, low-level tensor operations and top-level deck API remain unchanged.

**Before introducing a second physical method**, choose it once per run, record it on results and require the program and tensor paths to agree on shared cases. Keep NEC-2 as the default. The [numerical review](review-numerics.md#before-enabling-a-second-method) identifies the coupled conventions and saved-file limits. No method selector is needed today.

Run [`make check-compatibility`](../compatibility/acceptance/check.md) after a change to verify individual outcomes against the frozen development baseline. The [independent qualification](qualification.md) and [physical validation](../compatibility/validation/README.md) answer separate questions.

## Design brief for a native Python API

**The user describes what they would build. The solver determines how it behaves.** The installed [wire API](design.md) implements this workflow for one voltage source in free space or above homogeneous `GN 0` soil. The separate [deck API](backend.md) retains the NEC-2 interpreter. The [examples and searches](../experiments/design/README.md) use the installed implementation.

### First example — a multiband doublet

> I have room for a 20 m doublet. The ladder line has to run diagonally to the shack. What impedance will my tuner see, and where will the antenna radiate on the 40, 20 and 10 metre bands?

1. Describe the support positions, two 10 m arms, feeder route, wire dimensions, conductor spacing and ground conditions. Model the ladder line as two physical conductors so their coupling and radiation enter the same solve as the arms.
2. Connect each conductor to its arm at a shared joint. Place the source across the shack end of the line. Moving a joint moves every attached wire. The NEC-2 reader retains its historical connection rules.
3. Sweep each band. Report complex impedance at the shack and show how gain, pattern shape and takeoff angles vary with frequency. State the azimuth of each elevation cut. A claim about matching requires the tuner's operating limits.

In a **follow-up optimization example**, vary arm lengths and feeder routing within the available space, keeping the shack entry and electrical connections fixed. Express those relationships in Python and use [PyTorch derivatives](gradients.md) to explore the tradeoffs across bands.

Keep the midpoint current check as a **separate solver diagnostic**. In a symmetric free-space fixture, sum the complex currents at the feeder midpoint with both conductors oriented toward the antenna. Check cancellation with the line centered and a sign reversal under mirrored displacements. This tests symmetry and current orientation without asking the station owner to measure currents along the line.

Also check [power balance on a lossless free-space copy](../compatibility/validation/log.md#ladder-line-on-a-doublet). The wires and joints describe the real connection. The mesh determines the lengths of the segments meeting at each bend. Vary those lengths without changing the antenna, and check the full-sphere power integral and shack impedance before using a result to guide a design. The example over real ground has a different power budget.

The [routed doublet study](../compatibility/validation/mesh/design.md) sketches a future Python interface and exercises the existing tensor solver. Keeping the voltage across the same terminals can still leave a choice about how to represent its physical extent. Save that choice with the mesh. Keep the mesh fixed for each derivative and recheck after a change. At 7.1 MHz the guide-position derivative of shack resistance changed by 31% across three meshes even though each derivative agreed closely with finite differences. [Local power tests](../compatibility/validation/mesh/README.md) can identify suspect regions. After the first split, repeating a rule based on signed power contributions worsened the balance on four of five examples.

### Decisions from the physical wire prototype

1. **Keep two ways to enter the same numerical kernel.** Historical programs retain their interpreter. The [physical layout](../antsolve/design/physical.py) consists of named wire routes, shared points and one voltage rise. A pair of ordinary wires can carry common mode. The caller can vary dimensions in Python and differentiate the resulting tensors. No transmission-line object, deck round trip or optimizer state is needed in the solver.
2. **Give the mesh a separate lifetime.** [Compile](../antsolve/design/mesh.py) it from an initial layout and reuse it through each comparison. Joint incidence, drive support and cut fractions must be inspectable. Rebuild the physical points and resolve the excitation with every new geometry. A default tied to the highest frequency changed an existing 7.1 MHz result when the caller extended a sweep. Document that default as an initial estimate and supply explicit cuts for comparisons.
3. **Bind the result to the solve.** Keep geometry, drive, environment, frequencies and current expansion together. The [review](../experiments/design/review.md) found a plausible stale result after replacing only the voltage. The [solution](../antsolve/design/solver.py) now derives port quantities from its bound state. Angle projections reuse that state. The [diagnostics](../experiments/design/diagnostics.md) consume it separately.
4. **Keep design policy with the caller.** All [twelve remeshed selections](../experiments/design/results.md) improved their own baselines, yet 26 of 292 smaller comparisons reversed. Preserve per-band impedance and fields and compare finalists on several common meshes. The [power results](../experiments/design/balance.md) leave the choice of a physical feed approximation open. The installed solver performs one solve on the specified cuts. It never invokes a search.

### Separating mesh optimization from antenna design

**Choose the mesh with the antenna fixed. Vary the antenna with the cuts fixed.** The caller decides when to run another mesh study. The following decisions guide the native Python API.

The [dev9 review](wire-review.md) tested the installed API and the research client together. It moved explicit subdivision into the package, extended mesh comparisons and fixed two problems with differentiation. At a 2% request, local checks with small increments passed on eight layouts. All eight failed extra checks with different cut placements and counts. Selection policy remains experimental.

* **Connections.** Sharing a `Point` between conductor paths makes a joint. Sharing a dimension in Python can move two conductors together while leaving them electrically separate. Model ladder line with two ordinary wire paths. A helper that generates those paths should expose the actual terminal points for connections. Leave specialized constructors open until more layouts call for them.
* **Feed.** The two terminals of `Voltage` define the physical separation. Keep their locations, polarity and total voltage fixed during a mesh study. Record how the solver represents the excitation across the gap. The current straight driven span is a numerical approximation. For NEC-2 input, preserve the deck's own segmentation and excitation semantics. A driven segment's length alone cannot tell us the physical terminal separation.

| Operation | Responsibility | Status |
| --- | --- | --- |
| `mesh_for(...)` | Generate initial cuts from a length limit or explicit counts. | [`antsolve.design`](design.md) |
| `mesh.subdivide(...)` | Multiply wire and drive counts independently, preserving the joints. | [`Mesh`](design.md#check-the-numerical-result-separately) |
| `mesh_change(...)` | Compare two solutions for the same antenna and keep signed differences with their sample coordinates. | [Diagnostics](../experiments/design/diagnostics.md) |
| `optimize_mesh(...)` | Compare cuts for one antenna, drive, environment and frequency set. Return the chosen mesh and evidence for each requested measurement. | [Checkout experiment](../experiments/meshing/README.md) |
| `solve(..., mesh=mesh)` | Solve on the supplied cuts without modifying them. A call without a mesh may generate initial cuts. | [`antsolve.design`](design.md) |
| Geometry optimization | Rebuild the points using ordinary Python and PyTorch, keeping the joint relationships and fractional cuts fixed. Compare finalists on common meshes. | [Working example](../experiments/design/search.py) |

**The stability request belongs to the mesh study.** Record the tested frequencies, directions, measurements, mesh variants and observed changes. Assess impedance and gain separately. Leave untested quantities unassessed. A [free-space doublet](../experiments/design/diagnostics.md#what-a-mesh-study-can-establish) changed impedance by only 0.28% on refinement while its power deficit reached 6.52%. Report physical consistency independently.

If the study exhausts its budget before meeting the requested tolerance, **warn and return the best available result**. Include the tolerance, observed changes, unresolved measurements and study history in machine-readable diagnostics. A failed solve with no usable result remains an error.

Reuse the cuts across compatible layouts. The evidence stays with the conditions actually tested. Changing the antenna or extending a sweep can justify a fresh study. Mesh serialization, refinement policy and a production API for requesting stability remain open. The [mesh study](../experiments/meshing/README.md) compares several stopping rules against extra variations, including moves at each end of the ladder line.

## Findings and changes

| Finding | Decision and verification |
| --- | --- |
| The package initializer implemented simulations. Large modules combined parsing, geometry, scheduling, solving, measurements and reports. | Give the initializer a single job of exporting names. Move the API, card decoder, geometry builder, request types, numerical system, observations, result schema and listing sections into separate modules. [Dependency tests](../tests/test_architecture.py) reject package cycles, research imports, evaluator dependencies on printing, and kernels that reach up into the interpreter. |
| Building geometry from the first numerical result lost jobs with no solve. Repeatedly copying spans into an angle or frequency sweep also wasted memory. | Resolve a job at `GE` and keep it in `Program.structures`. Reference the same wires across drive changes. A geometry-only job now has zero actions and still emits its geometry. [Examples and historical checks](../tests/test_listing_controls.py) |
| A successful file write is an observable part of some jobs. A `WG` has no voltage port. | Use a separate `GreenResult`. Preserve action order, the subset of ordinary results, every save and the final named products. A Python call receives and returns bytes explicitly. Verify saved factors in both directions against native files. [Saved systems](ngf.md) |
| A new drive can reuse factors. A second report can reuse the entire solution. A new geometry can invalidate both. | Keep one active system per execution stream. Separate structural identity from solution identity. Keep coupling history out of the operator and terminate the original group explicitly. Use the same factor protocol for dense, saved and extended systems. [Reuse tests](../tests/test_backend.py) |
| A NumPy view marked read-only could expose the solver's mutable storage. | Detach on export and reconstruct the view from immutable bytes. Share geometry snapshots across compatible drives. [Ownership checks](../tests/test_architecture.py) include attempts to restore the write flag. |
| The file adapter held every observation, listing record and the complete encoded text at once. | Consume the ordered actions with one result of lookahead. Stream report blocks and plot rows into staged destinations. Delay publishing until rendering completes. [Failure tests](../tests/test_file_outputs.py) include a late failure, an occupied name and duplicate destinations. |
| Direct tensor edits could move a connected wire, create a new junction or switch EK choices while retaining stale topology. | Check explicit geometry overrides eagerly. Share endpoint parameters for fixed contacts. Rebuild the plan after a discrete change. [Domain checks](../tests/test_plan_domain.py) and [gradient evidence](gradients.md) |
| Equal output could hide the same missing table on both sides. | Check expected drives, observation grids, horizon clipping, pending near fields, current selection, sweeps and external files independently of the candidate. [Mutation tests](../tests/test_acceptance_coverage.py) remove the same records from both listings. |

The saved-system review uncovered a genuine distinction between input controls and the retained operator. Both original programs apply a continuation's `GE` to the old segments. NEC2DX can skip a matrix fill and retain near-field kernel state for an unextended saved system. The implementation scopes this to the current execution. A discontinuity feed after `GF` remains explicitly unsupported. [Measured restart behavior](ngf.md#restart-behavior) includes the resulting impedance changes.

## Project structure and API

Keep the package at repository root. The explicit package allowlist, isolated [wheel checks](../tests/check_wheel.py) and clean installation test protect the distribution boundary. Moving the research and compatibility histories now would break relative paths to pinned measurements. The default Make target runs the backend checks. The research runs and native executables remain opt-in.

Callers should import `simulate`, `parse_program`, `execute`, `wire_plan`, `read_grid` and `read_green` and the [published data types](../antsolve/__init__.py) from `antsolve`. The normal entry points retain their original signatures with optional saved-file inputs. Consumers that iterate over a deck containing `WG` should handle `GreenResult` or use `run.results`. Private module imports and positional construction of interpreter-owned records are unstable. This is a development API.

Keep `Plan` available under `antsolve.kernels` for the narrower differentiable wire calculation. A bare `Model` cannot express job order, the live table, network changes, saved-file dependencies or suppressed output. A second general-purpose model builder would require a second compatibility interpreter. The working optimization experiment uses a resolved fixed topology and a PyTorch graph for the objective. Passing the result through the independent reference remains a separate check.

## Follow-up review of how callers can get wrong answers

The first public assessment exposed input assumptions. A separate code review checked what could go wrong even on a supported deck. Four issues changed the design before any work on additional physics.

1. **Keep the drive and matrix settings together.** On a small dipole with a network the reported impedance was 31.16 + j2.62 Ω. Constructing `Plan(execution.model)` directly instead gave the unloaded 74.01 + j9.49 Ω. The raw model lacked the network. The [program adapter](backend.md#use-a-wire-calculation-in-pytorch) now carries over `KH` and grid lifetime. It explicitly refuses network, saved, incident, discontinuity and mixed cases for tensor work. The [gradient tests](../tests/test_backend_gradients.py) compare the ordinary supported path to full execution and guard exclusions.
2. **Validate a complete schedule before publishing.** A stream ending after one step of a three-frequency request previously produced a plausible report and plot. [Shared validation](../antsolve/results.py) now checks the action type, identity, order and count with bounded lookahead. Tests inject silent truncation, extra results, an exchanged action and a missing save. Existing staged side files are discarded on failure.
3. **Make worker failures recoverable.** A rejected deck could kill a Python process pool during exception reconstruction. The [worker tests](../tests/test_process_boundaries.py) submit invalid and valid inputs to one worker. They also transfer complete results with and without materialized file products. A later review found that returning one streamed result alone could restore writable NumPy arrays with pickle protocol 4. Each array-bearing record now [restores its own read-only buffers](../antsolve/kernels/arrays.py), preserving a shared solution across requests. The tests cover individual results, observations, patterns and geometry.
4. **Guard the boundaries in code.** Dependency checks now include imports through the root package and pin the established public names. The compiled wheel is checked in a fresh interpreter that blocks research imports. No historical executable participates in these solves.

The [independent assessment](../compatibility/acceptance/evidence/phase3/qualification/freeze.md) and subsequent regression runs have separate records. The later checks include an inactive `RP 4` screen and numeric `PIVOT` diagnostics. The original decision remains available under its original reader.

## Review of tensor inputs

A separate consumer review of the `dev4` wheel found four ways a caller could obtain credible values for the wrong antenna or operating point. The ordinary program interpreter already supplied correctly shaped arrays. We changed the tensor boundary before registering `dev5`. Its wheel passed the original reproductions, all five Python examples and both command-line examples. Interleaving ten programs, including concurrent calls, preserved their results and output bytes.

| Risk | Test and decision |
| --- | --- |
| A one-element voltage vector could energize every segment. A single value for a load could also reach the whole wire. | On an 11-segment, 0.5 m dipole the apparent feed impedance changed from 83.67 + j47.12 Ω to 10.70 + j6.93 Ω. Require a final dimension of `plan.n` on both overrides. Test [batches of explicit voltages and loads](../tests/test_backend_gradients.py) against complete decks. |
| Scalar angles could mix one frequency's phase with another's currents. | Preserve an observation axis of length one. Check a scalar pair against separate solves and vector inputs in [free space and over ground](../tests/test_plan_domain.py). |
| A three-frequency batch could divide each near-field coordinate by a different wavelength. | Accept one geometry and current solution for the host projection. Keep the segment axis distinct in [line charge](../tests/test_kernels.py) calculations. |
| A distributed load on a symmetric structure uses the dimensions of the first cell. Moving a copy independently could leave its old load in place. | Check corresponding loaded dimensions across cells and [share design parameters](gradients.md#symmetric-wires-and-distributed-loading). For independent changes, declare the separate wires explicitly. |

These decisions preserve the direct deck interface and allow fixed-topology optimization. The low-level API still relies on the caller to keep the correct geometry paired with each current solution. A shape check cannot detect an exchange of two equally sized arrays.

The review continued after the second assessment. One [two-geometry, two-frequency test](../tests/test_ground_batches.py) over lossy ground gave 107.623 + j81.896 Ω in a batch but 103.031 + j79.054 Ω on its own. The wavelength was aligned to the geometry axis when the axes happened to have equal length. Ground reflection now keeps the two segment axes for the matrix and one angle axis for the far field. The tests compare both square and rectangular batches with scalar calls, including a screened ground. A [dipole derivative example](gradients.md#differentiate-a-dipole-at-two-frequencies) checks all three slopes against deck perturbations. A second guard enforces the segment axis on current projections. Passing only the feed value could otherwise drive the field as though that value applied everywhere. The [ground contact check](../tests/test_plan_domain.py) also stops an override from moving a `GN 0` endpoint onto the plane without `GE 1`, consistent with a parsed deck.

## Signed power and numerical errors

A guard on `accepted <= 0` hid two complete voltage-source solutions. Both original NEC-2 programs can print finite negative input and radiated power, even for a passive structure. Preserve the sign in the API and the [historical gain floor](signed-power.md) in reports. Guard nonfinite values and zero denominators. The [physics log](../compatibility/validation/log.md#sign-of-the-input-power-on-closely-coupled-wires) separates the physical question from compatibility. A design search should reject a passive solution with a negative total before ranking its gain.

## Memory and ownership

The [sweep measurement](../compatibility/stream_check.py) uses the [standard dipole](../benchmarks/models/half.nec) at 290 MHz with a 0.125 MHz step and 3,660 samples per frequency. Each mode runs in a fresh Linux process with one numerical thread. Peak resident set includes the interpreter and PyTorch. CPU timer lines are removed when hashing output. The [raw measurements](../compatibility/acceptance/evidence/phase3/stream.json) contain inputs, sizes and hashes.

| Frequencies | Samples | Report | Collect all measurements and render | Stream to file |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 14,640 | 1.71 MiB | 242.0 MiB | 239.4 MiB |
| 64 | 234,240 | 27.30 MiB | 327.9 MiB | 239.4 MiB |

Both output hashes matched at each size. This is a check of sweep lifetime on one machine. A larger single matrix or observation grid can still increase the peak. The in-memory path intentionally retains the caller's individual results. Reproduce with `python -m compatibility.stream_check`.

## Evidence for the refactor

We kept a detached worktree at `6592130`, after the main historical compatibility additions and before the structural changes. We compared all three files for each of the inventory, smoke and variants suites to `7a55c3a`. [All nine hashes matched](../compatibility/acceptance/evidence/phase3/refactor.json), including the untimed candidate hashes and worst discrepancies. This check covers every pair with an available reference. The [current inventory](../compatibility/acceptance/evidence/phase3/inventory/summary.tsv) includes the later compatibility changes. Only the Tonna candidate hash changed in those nine files. Its 13,038 numerical cells and the scores remain identical.

For a separate check, the [native controls](../compatibility/acceptance/evidence/phase3/native/) cover saved-system cross-reads, continuations, geometry, plots, ground and matrix traces. The [ten wheel examples](../tests/check_wheel.py) run with the package loaded directly from its archive and research imports blocked. The exact deployment and verification records belong to the [phase report](phase3.md).

## Remaining boundaries

* A complete schedule and one physical observation grid still have to fit in memory. The mixed saved-system path assembles an intermediate full matrix. Claim no general speedup for a geometry extension.
* Host-specific binary formats and a few non-reproducible or unsafe inputs remain explicit limits. The file adapter requires a filesystem that supports hard links. A failure while copying to a pipe can leave successfully published side files.
* Keep validation of new physics, greater scale, optional kernels and optimizer features behind the [compatibility decision](../ROADMAP.md#how-to-measure-99). The independent assessment measures one selected workload. It cannot establish all-card coverage or physical accuracy.
