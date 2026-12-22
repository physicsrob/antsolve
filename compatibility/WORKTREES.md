# Local repository and worktrees

A separate local repository lives at `.worktrees/main` under the original workspace. The workspace root's `.git` could not be initialized in this sandbox. The new repository uses a normal writable Git directory of its own and has no remote. The original input files remain in the workspace. All paths below start in that original workspace.

```sh
git -C .worktrees/main status --short --branch
git -C .worktrees/main worktree list
git -C .worktrees/main log --oneline --first-parent
git -C .worktrees/main diff --stat baseline-study..main
```

`baseline-study` tags commit `64a86ead031d1fd34697def0d4233aafc3414a87`, the 429 tracked files in the original feasibility snapshot. The checked-out `main` branch holds the integrated result. Original studies, source decks and recorded numerical experiments can be compared against the baseline directly. Public archives, local compilers, the supplied NEC-5 PDF, virtual environments and raw execution directories are outside Git.

| Branch and directory suffix | Purpose |
| --- | --- |
| `main` | Canonical checkout, shared local Git objects and integrated tests |
| `robustness/geometry`, `robustness/power` | [Deck contacts and the power bound over soil](../experiments/solvers/robustness/follow-up.md) |
| `robustness/gradients` | [Sommerfeld wire reversal and an independent derivative check](../experiments/solvers/robustness/soil-gradients.md) |
| `robustness/resources`, `robustness/safeguards` | [Job limits](../docs/cli.md#limit-the-size-of-a-job), close wires, bend classification, design replay and scientific checks |
| `robustness/integration` | Combined solver, saved system revisions, documentation and verification |
| `release/runtime`, `release/cli`, `release/selection` | Installed methods, CLI selection and explicit mesh studies |
| `release/examples`, `release/audit-userflow`, `release/nbs` | [Antenna examples](../examples/README.md), PyTorch optimization and [NBS measurement replay](validation/nbs.md) |
| `release/audit-operator`, `release/audit-combinations` | File output failures and finite-ground restarts |
| `architecture/gradients` | [Reciprocal quadrature](../experiments/solvers/radii.md#equal-radii-and-gradient-tracking), wire tests and field derivatives in `review-gradients` |
| `architecture/controls` | [Restart controls](../experiments/solvers/checkpoints.md), [extension checks](../tests/test_solver_extension.py) and mesh selection in `review-controls` |
| `architecture/resources` | [Gradient memory study](../experiments/solvers/resources.py), design searches and [factor lifetimes](../tests/test_solver_schedule.py) in `review-resources` |
| `parity/ground`, `parity/combinations` | [Ground quadrature](../experiments/solvers/ground.md) and [crossing kernel boundaries](../tests/test_solver_combinations.py) |
| `parity/loads`, `parity/circuits` | [LD 0–5](../experiments/solvers/loading.md) and [NT, TL and CP](../experiments/solvers/circuits.md) |
| `parity/surfaces`, `parity/discontinuity` | [Patches and wire contacts](../experiments/solvers/surfaces.md) and [EX 5](../experiments/solvers/discontinuity.md) |
| `parity/extension`, `parity/audit` | [Saved system updates](../experiments/solvers/extension.md) and [program audit](../experiments/solvers/coverage.md) |
| `parity/radius-tests` | Independent [three-way junction integrals](../tests/test_solver_radii_weak.py) |
| `solvers/scheduler`, `solvers/measurements` | [Shared deck execution](../antsolve/backend.py) and [physical diagnostics](../antsolve/design/diagnostics.py) |
| `solvers/load_tests`, `solvers/loading` | [Independent circuit tests](../tests/test_solver_loads.py) and [series impedances](../experiments/solvers/loading.md) |
| `solvers/ground`, `solvers/controls` | [Perfect and homogeneous ground](../experiments/solvers/ground.md) and [EK and KH](../experiments/solvers/controls.md) |
| `research/bendwire`, `research/bendfan` | [Rounded wire controls](../experiments/bends/wire.md) and [three-way wire junctions](../experiments/bends/fan_wire.md) |
| `research/bendloop`, `research/bendtem` | [Closed ring](../experiments/bends/loop.md) and [two-wire line](../experiments/bends/tem.md) references |
| `research/bendflux`, `research/bendtest` | [Poynting flux](../experiments/bends/local.md) and [tangential field](../experiments/bends/boundary.md) at the metal |
| `research/bendtri`, `research/bendrwg`, `research/bendcheck` | [Triangular geometry](../experiments/bends/facets.md), [edge currents](../experiments/bends/triangles.md) and [independent checks](../experiments/bends/test_pairs.py) |
| `research/galerkin-kernel`, `research/galerkin-panels` | [Controlled wire study](../experiments/galerkin/README.md), cylinder interactions, linear currents and off-center probes |
| `research/galerkin-reference`, `research/galerkin-rims` | [Spectral references](../experiments/galerkin/reference.md), coupled cylinders and zero-tip sinusoidal controls |
| `research/galerkin-flux` | [Local power check](../experiments/galerkin/flux.md) at both ends of the explicit doublet feeder |
| `review/wire-state`, `review/wire-contract`, `review/wire-trials` | [Wire API review](../docs/wire-review.md), differentiable radii, rejected meshes and PyTorch transforms |
| `review/wire-comparison`, `review/mesh-evidence` | Signed comparison results and [replay of mesh stability requests](../experiments/meshing/evidence/thresholds.csv) |
| `api/layout`, `api/diagnostics`, `api/wheel`, `api/audit` | [Installed physical wire API](../docs/design.md), layout checks, diagnostics, installation and independent audit |
| `research/meshing-replay`, `research/meshing-audit`, `research/meshing-audit-checks`, `research/meshing-energy` | [Mesh selection study](../experiments/meshing/README.md), independent assembly, decision verification and energy audit |
| `research/meshing-qa`, `research/meshing-client`, `research/meshing-review`, `research/meshing-report-review` | Selection failures, differentiable reuse, test cases and review |
| `research/meshing-local`, `research/meshing-steps-qa`, `research/meshing-free`, `research/meshing-second` | [Follow-up](../experiments/meshing/confirmation.md) on local motions, step size and free-space power |
| `research/design-physical`, `research/design-mesh`, `research/design-search` | [Physical wire prototype](../experiments/design/README.md), frozen cuts and geometry optimization |
| `research/design-checks`, `research/design-review` | [Physical diagnostics](../experiments/design/diagnostics.md) and [independent API review](../experiments/design/review.md) |
| `research/design-native`, `research/design-switch`, `research/design-balance` | [Historical replays](../experiments/design/native.md), fixed-mesh kernel transition and free-space power checks |
| `research/mesh-laws`, `research/mesh-wire`, `research/mesh-theory` | [Local power study](validation/mesh/README.md), Maxwell identities, axial filament limits and independent line work |
| `research/mesh-prediction`, `research/mesh-cuts`, `research/mesh-repeat` | Frozen first choices, nested power boxes and a second refinement test |
| `research/mesh-design` | Feed placement, mesh provenance and fixed-topology optimization study |
| `review/closeout` | Integrated dev7 check, package changes and [architecture decisions](../docs/architecture-review.md#decisions-after-the-dev6-freeze) |
| `review/compatibility-check` | Initial [regression command](acceptance/check.md) and development baselines |
| `review/review-api`, `review/review-numerics`, `review/review-tensors` | API, factor lifetime, differentiation and performance reviews |
| `phase3/phase3` | Integrated saved files, wire and plot behavior, architecture review, development reports and public assessment |
| `phase3/greens`, `phase3/gf_contacts`, `phase3/plfiles` | Native saved-file exchange, added connections and plot products |
| `phase3/wiregeom`, `phase3/wire_shapes`, `phase3/segment_order` | Wire declarations, contacts, terrain and transformed segment geometry |
| `phase3/domain`, `phase3/action_validation`, `phase3/process_boundaries` | Fixed-topology inputs, action validation and worker transfers |
| `phase3/reserve`, `phase3/catalog` | Source provenance, static preflight and independent model selection |
| `phase3/qualified-candidate` | Fixed source of the first assessed wheel and reader, commit `7a55c3a` |
| `phase3/regression-candidate` | Post-assessment integrated backend, commit `7a124d0` |
| `phase3/diagnostic_rows`, `phase3/echo_checks` | Historical network warnings, frequency visits and observation completeness |
| `phase3/fresh` | Source verification and input lock for the second independent sample |
| `phase3/second-candidate` | Source for the second assessment and scorer at `2c5d452`, with the revised wire tensor API |
| `phase3/load_fields`, `phase3/ex_fields`, `phase3/single_ex`, `phase3/signed_power` | Historical voltage, impedance, loading and signed power controls |
| `phase3/coastal`, `phase3/worker_snapshots` | Separate generator study, result ownership and batched geometry checks |
| `phase3/replay-candidate` | Source of the [dev6 wheel and reviewed reader](acceptance/evidence/phase3/dev6/README.md) at `1acd5c0` |
| `phase3/fr_fields`, `phase3/near_axis`, `phase3/pivot` | Frequency consumption, near-wire observations and historical diagnostic output |
| `phase2/phase2` | Mixed system, interpreter, reports, cross-profile integration and qualification tools |
| `phase2/somnec` | Ground-table generation, native grid checks and source controls |
| `phase2/ground_kernel` | Ground interaction, near fields and additional historical excitation kernels |
| `phase2/panels` | Patch construction, contacts and independent report checks |
| `phase1/phase1` | Package, interpreter, structured results, writer, derivative checks and integration |
| `phase1/numerics` | Historical PyTorch wire kernels, reference traces and generated variants |
| `phase1/networks` | NT/TL circuits, terminal currents and control-state tests |
| `phase1/acceptance` | Independent behavioral, numerical and layout comparisons |
| `compat/fortran` | Archived compiler builds, execution guards, ground grids and pilot |
| `compat/models` | Public examples, source audit and reserved inputs |
| `compat/validation` | Independent physical checks and deferred physics log |
| `compat/lineage` | 1981 listing, manual transcriptions and fixed-reader restoration |
| `compat/contracts` | Card requirements, native diagnostics and output files |
| `compat/sequences` | Control-state transitions and order witnesses |
| `compat/grammar` | Lexical tests of five native readers |
| `compat/printed_grammar` | Comment labels and numeric editing in the recovered reader |
| `compat/smoke` | Twelve standalone cases and checker |
| `compat/frequency` | Deliberately shifted, separate input controls |
| `compat/integration` | Candidate execution, report reader, measurement and replay |
| `compat/printed` | Recovery and GNU build of NEC and SOMNEC directly from the 1981 scan |
| `compat/paper_tables` | Cell-level guide comparison and capacity controls |
| `compat/historical` | Wire pairs, out-of-core storage and ground record checks |
| `compat/surfaces` | Fixed-column public examples, surface currents and fresh-frequency controls |
| `compat/printed_candidate` | Historical output layout and fixed-card comparisons with PyTorch |
| `compat/intermediates` | Identical-system PyTorch solves and assembly comparisons |
| `compat/trace_1981` | Unrounded historical solves, interaction branches and disk factorization |
| `compat/review` | Independent fixed and free report recount, reference and boundary review |
| `compat/change_cases` | GM tag behavior and absolute source controls |
| `compat/lifetimes` | Terminal network state and independent circuit checks |
| `compat/limits` | Table capacities, sample order and preflight rejection |
| `compat/ngf` | Saved wire matrices and transform scopes |
| `compat/frozen` | Load and network scope after GF |
| `compat/joins` | Wire junctions, ground contact and symmetry |
| `compat/patch_join` | Saved patch subdivision and residual current |
| `compat/ground_reference` | Reproduction of the Delaware height table from the author's own code |
| `compat/impedance` | ZO and Z0 source versions and historical response |
| `compat/diagnostics` | Numbered diagnostic conditions, program actions and bounded trials |
| `compat/coverage` | Evidence index and open checks for each requirement |

For example, `compat/models` is checked out in `.worktrees/models`. The branches preserve the work streams as they were integrated. Run the complete suite from `main`. Some individual research branches depend on files from sibling branches that are available together on `main`.

The ordinary workspace files are a **verified snapshot** of the integrated sources. New edits do not auto-sync. For subsequent work, edit `.worktrees/main` or create another branch and worktree. A new worktree does not need a copy of the downloaded archives.

```sh
git -C .worktrees/main worktree add -b compat/next ../next main
make -C .worktrees/next PY="$PWD/.venv/bin/python" \
  SCI="$PWD/.venv-scipy/bin/python" NEC_MODEL_CACHE=../../.build/model-sources test-backend test-compat
```

For native experiments, pass `--build ../../.build/reference` to the appropriate runner from the new tree. Use a fresh ignored output directory there. Keep exact inputs and precision metadata with every new observation. Never commit user-specific antenna data as public regression evidence.

The local `.build/nec-neo-robustness.bundle` preserves `main`, the six `robustness/` branches and the baseline tags. Each robustness branch has a worktree named `.worktrees/robust-` followed by the branch suffix, for example `.worktrees/robust-power`. Use the integrated code for saved calculations. The version 5 checkpoint change landed with the merge of the gradient work. The [follow-up](../experiments/solvers/robustness/follow-up.md) records the independent checks and the remaining reflection-ground limitation. The new build is for local development. The files under `dist/` still identify the earlier RC2 package.

The local `.build/nec-neo-0.1.0rc2.bundle` contains the [default solver](../docs/galerkin.md), [compatibility mode](../docs/solver-interface.md) and [release verification](acceptance/evidence/rc2/README.md) on `main` with both existing baseline tags. It includes the research checkout. Keep it local while the [distribution review](../docs/release.md#before-publication) is open.

The earlier `.build/nec-neo-0.1.0rc1.bundle` contains the [two-solver release candidate](../CHANGELOG.md), [architecture review](../docs/solver-architecture-review.md) and [release verification](acceptance/evidence/rc1/README.md) on `main` with both baseline tags. The [release guide](../docs/release.md) explains how to check the wheel and source archive under `dist/`. The bundle is for local development and includes research material excluded from both packages.

The earlier `.build/parity.bundle` contains [the extended checkout solvers](../experiments/solvers/README.md) and [dev11 verification](acceptance/evidence/dev11/README.md). It carries `main` and both baseline tags. The package in `dist/` retains the NEC-2 default. Use the checkout to run both methods.

The earlier `.build/parallel.bundle` contains the [shared solver work](../docs/solver-interface.md) and [dev10 verification](acceptance/evidence/dev10/README.md) on `main` with the two existing tags. The wheel and source distribution live in the original workspace's `dist/`. The bundle contains Git objects only. The checkout experiments require NumPy and CPU PyTorch.

The local `.build/bends.bundle` holds the [bend and junction experiments](../experiments/bends/README.md), preceding work on `main` and both baseline tags. The [reproduction instructions](../experiments/bends/methods.md#reproduce-the-study) cover the required compiler and Python packages. The experiments use the included fixtures and do not require the private reference archive.

The local `.build/design-review.bundle` contains the [dev9 review](../docs/wire-review.md), [package verification](acceptance/evidence/dev9/README.md) and both existing tags. The wheel and source archive are in `dist/` in the original workspace. The bundle excludes build products and reference archives.

The local `.build/physical-api.bundle` captures the [dev8 package](acceptance/evidence/dev8/README.md) and [mesh study](../experiments/meshing/README.md) on `main` with both existing tags.

The local `.build/native-design.bundle` captures the [design study](../experiments/design/results.md) and its predecessors on `main` with the two existing tags. See the [reproduction commands](../experiments/design/README.md#reproduce-the-study) for a clean checkout. The historical replay additionally needs the pinned builds.

The local `.build/mesh-study.bundle` captures the [mesh research](validation/mesh/README.md) integrated on `main` with the two existing tags. The numerical tests require the normal Python environment. The optional historical comparison needs the reference executables from the original workspace.

The local `.build/compatibility-dev7.bundle` holds integrated `main` and both baseline tags. It excludes raw captures. A clone can run `make test-backend` offline with the runtime dependencies installed. The [full check](acceptance/check.md) also needs the private reference archive.

The [compatibility baseline](acceptance/evidence/phase3/dev6/spot/freeze.md) is tagged `compatibility-dev6`. The local bundle `.build/compatibility-dev6.bundle` includes that tag and the subsequent [five-design results](acceptance/evidence/phase3/dev6/spot/README.md) on `main`. The earlier Phase 3 bundle below is preserved for its original verification record.

A local Git bundle is available at `.build/nec-neo.bundle` in the original workspace. It captures the local refs at handoff. It contains Git history only. The standalone [fixed](smoke/nec1981-smoke.zip) and [free](smoke/nec2dx-smoke.zip) kits are smaller artifacts for trying the cases elsewhere.

The original workspace also holds local executables at `.build/printed/nec` and `.build/printed/somnec`, a two-report [dipole example](reproduce.md#inspect-a-historical-comparison) under `.build/half-1981/` and the integrated replay at `.build/recovered-run/`. Use `run=.build/recovered-run` in those instructions to inspect existing reports. Regenerate ignored files on another host.

```sh
git -C .worktrees/main bundle verify ../../.build/nec-neo-0.1.0rc2.bundle
git clone -b main .build/nec-neo-0.1.0rc2.bundle /path/to/new/antsolve
```
