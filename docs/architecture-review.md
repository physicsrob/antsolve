# Architecture review before independent qualification

**Decision. Keep a single backend, with the NEC program as the public unit of work and PyTorch as the numerical core.** Keep the in-memory API for analysis and the iterator for large schedules. Neither the reference executables nor the validation package participate in a production solve. The [architecture](../ARCHITECTURE.md) specifies current responsibilities. This review describes what we changed and why.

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

Callers should import `simulate`, `parse_program`, `execute`, `read_grid` and `read_green` and the [published data types](../necneo/__init__.py) from `necneo`. The normal entry points retain their original signatures with optional saved-file inputs. Consumers that iterate over a deck containing `WG` should handle `GreenResult` or use `run.results`. Private module imports and positional construction of interpreter-owned records are unstable. This is a development API.

Keep `Plan` available under `necneo.kernels` for the narrower differentiable wire calculation. A bare `Model` cannot express job order, the live table, network changes, saved-file dependencies or suppressed output. A second general-purpose model builder would require a second compatibility interpreter. The working optimization experiment uses a resolved fixed topology and a PyTorch graph for the objective. Passing the result through the independent reference remains a separate check.

## Memory and ownership

The [sweep measurement](../compatibility/stream_check.py) uses the [standard dipole](../benchmarks/models/half.nec) at 290 MHz with a 0.125 MHz step and 3,660 samples per frequency. Each mode runs in a fresh Linux process with one numerical thread. Peak resident set includes the interpreter and PyTorch. CPU timer lines are removed when hashing output. The [raw measurements](../compatibility/acceptance/evidence/phase3/stream.json) contain inputs, sizes and hashes.

| Frequencies | Samples | Report | Collect all measurements and render | Stream to file |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 14,640 | 1.71 MiB | 242.0 MiB | 239.4 MiB |
| 64 | 234,240 | 27.30 MiB | 327.9 MiB | 239.4 MiB |

Both output hashes matched at each size. This is a check of sweep lifetime on one machine. A larger single matrix or observation grid can still increase the peak. The in-memory path intentionally retains the caller's individual results. Reproduce with `python -m compatibility.stream_check`.

## Evidence for the refactor

We kept a detached worktree at `6592130`, after the main historical compatibility additions and before the structural changes. We compared all three files for each of the [inventory](../compatibility/acceptance/evidence/phase3/inventory/summary.tsv), [smoke](../compatibility/acceptance/evidence/phase3/smoke/summary.tsv) and [variants](../compatibility/acceptance/evidence/phase3/variants/summary.tsv) suites. All nine matched byte for byte, including the untimed candidate hashes and worst discrepancies. The check covers every pair with an available reference. The archived scores retain all guards.

For a separate check, the [native controls](../compatibility/acceptance/evidence/phase3/native/) cover saved-system cross-reads, continuations, geometry, plots, ground and matrix traces. The [ten wheel examples](../tests/check_wheel.py) run with the package loaded directly from its archive and research imports blocked. The exact deployment and verification records belong to the [phase report](phase3.md).

## Remaining boundaries

* A complete schedule and one physical observation grid still have to fit in memory. The mixed saved-system path assembles an intermediate full matrix. Claim no general speedup for a geometry extension.
* Host-specific binary formats and a few non-reproducible or unsafe inputs remain explicit limits. The file adapter requires a filesystem that supports hard links. A failure while copying to a pipe can leave successfully published side files.
* Keep validation of new physics, greater scale, optional kernels and optimizer features behind the [compatibility decision](../ROADMAP.md#how-to-measure-99). The independent assessment measures one selected workload. It cannot establish all-card coverage or physical accuracy.
