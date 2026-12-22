# Antsolve architecture

A [deck](docs/backend.md) is an ordered program that can request many solutions, reports and files. A [wire design](docs/design.md) describes physical conductors and a source. Its solution retains the live PyTorch computation for derivatives. Both use the same [choice of solver](docs/solver-interface.md). The result types suit the work each caller wants to do.

## Two interchangeable solvers

The installed `DefaultSolver` and `NEC2` classes implement the same four operations. Both interfaces use `DefaultSolver()` unless you select compatibility mode. It integrates the equation along wires using Galerkin testing, adds internal knots near wire ends and bends, and accounts for the short-range potential on round conductors. `Galerkin` remains a constructor alias. Choose `NEC2()`, `antsolve.compat` or `--compat` to reproduce the historical calculation on the supplied cuts. See [how we made this choice](docs/galerkin.md).

| Operation | Input | Output |
| --- | --- | --- |
| `simulate` | A deck as text or bytes | A `Run` with results, lazy listing and ancillary files |
| `execute` | An interpreted `Program` | An iterator over solves and saves |
| `read_green` | Bytes from a saved job | A method-checked `SavedGreen` for continuing a program |
| `solve` | Named conductors, a voltage span and a frequency or sweep | A tensor `Solution` on the supplied or initial cuts |

* **Shared inputs and outputs.** Interpret the deck once, retaining its ordered actions, resolved connections, segment and patch identities, sources, loads and requested observations. Keep the live dimensions of a Python design available to autograd. Each entry point keeps its result types, units, ordering and measurement definitions across solvers.
* **Solver responsibilities.** Choose the numerical representation, assemble and solve the equations, then evaluate the requested physical quantities. Keep basis coefficients and factors private to the formulation. Preserve explicit mesh choices during a solve. Mesh optimization remains a separate step. Internal subdivisions must preserve the metal, drive extent, attachment points and original reporting locations.
* **Capability gaps.** Identify the selected solver in run provenance. Report unsupported operations explicitly and count them against parity. Never substitute another solver. For saved systems, distinguish the ability to save and resume a calculation from the ability to read historical NEC-2 factors. A factorization depends on its formulation. File interoperability needs a separate check.

### Shared execution and measurements

The [two-solver review](docs/solver-architecture-review.md) traces a drive from each input route to a measurement. The [solver API](antsolve/solvers/api.py) binds the choice of method. The numerical implementation has no dependency on decks, file formats or research fixtures. [Import and signature tests](tests/test_solver_architecture.py) enforce that split.

The [deck scheduler](antsolve/backend.py) owns the lifetime of one prepared system and its driven response. A method supplies preparation, excitation and a save operation. The response pairs a result record with a field projector bound to that solution. For networks and coupling, the method also supplies currents induced by terminal test voltages. This lets an observation reuse the response and a new drive reuse the factors. The [common sampler](antsolve/observations.py) selects the grids and units. [One writer](antsolve/writer.py) renders either layout from the same records.

The [circuit calculation](antsolve/networks.py) uses terminal admittance in siemens and voltage in volts. It handles terminal ordering, line and network cards, floating voltages, diagnostics and loss for both adapters. Each adapter measures the currents from the final drive with its own basis. Check Kirchhoff's law with those currents.

A [design solution](antsolve/design/solver.py) provides tensor measurements and carries its own field implementation. Its [diagnostics](antsolve/design/diagnostics.py) work from these fields, normalization constants, load loss and physical snapshots. They require the same method and physical layout for comparisons between meshes. All these measurements use code in the installed package.

The [common diagnostics](antsolve/solvers/diagnostics.py) take a solved
state. Wire, axial and surface solutions retain the PyTorch graph.
The [deck check](antsolve/solvers/_pattern_power.py) integrates stored
complex field samples without calling a solver or changing the report.
When only the sky is visible, it reports excess over available power
and leaves the ground contribution unknown. [Worked checks](docs/diagnostics.md)
distinguish this bound from a complete power budget.

The [wire problem](antsolve/solvers/problem.py) resolves loads and drives onto physical intervals before internal subdivision. [Component tests](tests/test_solver_components.py) compare deck and design measurements on the same loaded dipole in free space, above a perfect conductor and over homogeneous soil. The [independent termination test](tests/test_solver_termination.py) uses individual segment drives on a bare T junction to reconstruct its three loaded ports.

The [wire assembly](antsolve/solvers/integrals/assembly.py) computes reactions between three local currents on each pair of intervals. It combines direct, reflected and soil terms, adjusts charge at junctions and projects onto [sinusoidal tests](antsolve/solvers/sinusoidal.py). Antsolve adds a [reciprocal finite-radius correction](antsolve/solvers/integrals/cylinder.py). The radiating term on electrically tiny pairs uses the smooth series for the outgoing Green function. Ordinary drives and discontinuities share the tested map. Incident fields and wire tests of patch fields use a separate receiver grid. The [checkpoint version](antsolve/solvers/checkpoint.py) identifies the equation represented by the saved LU.

[Block assembly](antsolve/solvers/integrals/blocked.py) keeps large grids from needing the full matrix of local reactions. For each block it computes all nine interactions per interval pair, applies the same current basis on both sides and adds the result to the final dense system. Basis functions crossing a block boundary contribute on both sides. The LU factorization and stored equation are unchanged. [Tests](tests/test_solver_blocked.py) force block boundaries through a small branched structure, then compare operators, drives, fields and a saved-system restart.

### Testing interchangeability

The [solver studies](experiments/solvers/README.md) call the installed implementation. The tests also force the shared wire adapter for unrefined NEC-2 to check it independently of the historical fast path. Run `make test-solvers` for the interface tests and the [113 recorded runs](experiments/solvers/replay.csv). The [capability audit](experiments/solvers/coverage.md) checks 87 complete programs through three paths, including NEC-2 with the ordinary executor bypassed.

The integrated method changes the wire testing, terminal work and the coupling between [wires and surfaces](experiments/solvers/surfaces.md). It shares the magnetic surface equations. Its [checkpoint](experiments/solvers/checkpoints.md) owns its mesh and numerical controls. A continuation can [reuse unchanged factors](experiments/solvers/extension.md), replace changed equations or refactor when a saved kernel changes. Keep method-specific checkpoints distinct from native NGF even though the interpreter supplies the same output names.

The [dipole test](tests/test_galerkin_inputs.py) compares the [half-wave deck](benchmarks/models/half.nec) with its equivalent Python design on matching cuts. It repeats the comparison with the feed moved from segment 11 to segment 7. For each formulation it checks complex impedance, accepted power, all 21 oriented center currents and both complex field components in all 3,660 pattern rows. NEC-2 uses both public entry points. A lower-level Galerkin test takes both compiled inputs directly. The [solver design checks](tests/test_solver_design.py) also use the public methods. Run it with `python -m unittest tests.test_galerkin_inputs`.

The [subdivision tests](tests/test_solver_sampling.py) compare the original deck to explicitly expanded geometry for both segment 11 and segment 7. They verify the voltage over the same span and 21 current samples when each interval has two or three internal pieces. The [design tests](tests/test_solver_design.py) check a dipole, Yagi, explicit feeder, unequal subdivision of one drive and a mesh search followed by differentiation. A [different current basis](tests/test_solver_basis.py) returns 21 samples from 20 unknowns.

**Feed current and current at a segment center are distinct measurements.** With a uniform applied field the mean current over the driven span gives the source work. Antsolve uses that mean. NEC-2 samples the center on each driven piece. Both preserve the center for reported current rows. For the [21-segment dipole](benchmarks/models/half.nec) the resulting impedances are 85.000 + j49.346 Ω with Antsolve and 84.816 + j48.009 Ω in compatibility mode. The equation also changes between methods.

Run the same applicable cases through both solvers. Check [historical numerical agreement](compatibility/acceptance/criteria.md) on NEC-2. Assess improvements against [independent references](experiments/galerkin/reference.md), mesh changes, [local conservation checks](experiments/bends/local.md) and cost at comparable accuracy. Agreement between the two input routes tests the interface. It cannot establish physical accuracy.

## Surface assemblies in Antsolve

The [ladder-fed doublet](docs/ladder-fed-doublet.md) constructs one
continuous rounded conductor, with a separately specified voltage span.
The [API review](docs/surface-api-review.md) describes how its two leg
selectors survive changes in panel count. The builder has no special
line equations. The same current basis covers the arms, bends and
feeder, so an asymmetric load can excite both modes.

[`DefaultSolver.prepare_surfaces`](docs/assemblies.md) snapshots the geometry
and drive regions at one frequency. A [port](antsolve/solvers/joint/ports.py)
can share a conductor with other ports. Distinct metal bodies follow the
first occurrence of their ports, then passive metals, then dielectric
boundaries. Each body has a current space, material and rigid displacement.
The [prepared system](antsolve/solvers/joint/solve.py) can omit passive metal
or individual dielectric boundaries while reusing unchanged interactions.

* [Geometry](antsolve/solvers/joint/round.py) sweeps circular cross sections
  along straight and curved panels. Axial and circumferential currents share
  a moving frame. A closed path identifies the two end rings, including
  their angular coordinates. [Feeder measurements](antsolve/solvers/joint/feeder.py)
  orient the physical currents on both conductors before resolving common
  and differential currents.
* [Triangle meshes](antsolve/solvers/joint/mesh.py) carry currents across
  shared edges on open sheets and closed solids. A [stepped or branched
  tube](antsolve/solvers/joint/junction.py) or [rod meeting a sheet](antsolve/solvers/joint/bond.py)
  forms one metal body. The mesh joins the contact itself. Separately
  movable conductors must still have clearance.
* [Assembly](antsolve/solvers/joint/assembly.py) checks separations and
  dispatches [native integrals](antsolve/solvers/joint/_native.py) by body
  type. Round metal can add a [conductivity term](antsolve/solvers/joint/loss.py).
  The [reciprocal matrix](antsolve/solvers/joint/_system.py) stores one
  direction of each coupling. Reversing a reaction transposes it and
  changes the sign at each magnetic-current end. The complete system
  includes scattering between every pair of solids.
* A [thin jacket](docs/insulated-doublet.md) follows its round metal body.
  A [volume basis](antsolve/solvers/joint/_polarization.py) represents
  polarization inside the insulation. [Coverage](antsolve/solvers/joint/_coverage.py)
  selects the covered intervals and the inner radius. Bound charges on
  the curved surfaces and any exposed annular ends interact with one another and with
  charge on all the conductors. A [projection](antsolve/solvers/joint/_projected.py)
  carries the leading polarization currents into the existing radiation,
  ground and solid operators. The [joint elimination](antsolve/solvers/joint/_jacket.py)
  corrects the reactive near interactions and the right-hand side for each
  drive. It recovers physical metal currents for terminals and conductor
  loss, and the polarization field for heat in each jacket. Field
  evaluation uses the projected sources stored separately in the solution.
* A planar [ground interface](antsolve/solvers/joint/_earth.py) adds
  reflected self and mutual reactions to the air calculation. The
  [angular spectrum](antsolve/solvers/joint/_spectrum.py) includes both
  travelling and evanescent waves. Each has two polarizations. Reflection
  and transmission share the downward projections of each body's
  currents. A [layered medium](antsolve/solvers/joint/_layer_modes.py)
  replaces the half-space reflection coefficients at each spatial
  frequency. The sky integral uses the separate far-field evaluator.
* A [finite material stack](antsolve/solvers/joint/composite.py) has one
  translation and multiple permittivities. Local closed surfaces share
  edge coefficients. Eliminating the internal currents leaves the
  exterior interface seen by the rest of the assembly. The power
  calculation therefore reports absorption for the stack as a whole.
* PyTorch solves one or more excitation columns together. The same drive
  weights measure terminal current. [Power](antsolve/solvers/joint/power.py)
  uses coherent radiation, conductor work and the incident field on each
  dielectric due to all other sources. The [derivatives](antsolve/solvers/joint/gradients.py)
  recompute partials per interacting pair. Only fixed numerical operators
  enter the preparation cache. [Memory checks](antsolve/solvers/joint/budget.py)
  include the full system, port count, drive batch and gradient workspace.

The [single-block](experiments/joint/README.md), [assembly](experiments/assembly/README.md),
[site](experiments/field/README.md) and [routed insulation studies](experiments/sleeve/README.md)
are outside the package. Existing wire and deck calls never select this
interface automatically.

The [dielectric self reaction](antsolve/solvers/joint/solid.py) collects
static magnetic coupling between vertex loops in the same integration
as the dynamic operator. [A graph Laplacian solve](antsolve/solvers/joint/_loops.py)
removes the spurious static term only on that subspace. This preserves
reciprocity and periods around holes. Cached and live assembly both
enable it. The material partial is unchanged because the removed
term is independent of permittivity. The low-level matrix retains
an uncorrected path to reproduce earlier experiments.

The [PEC diagnostic](antsolve/solvers/joint/_resolution.py) works on
a solved current and a straight, undriven stretch of round metal.
It reconstructs the exterior trace near seams and separates unresolved
angular content from sensitivity to the field sampling rule.

## Insulated dipole

The [dipole method](docs/insulation.md) uses rotational symmetry and
reflection across the feed. It solves for the azimuthal magnetic field
in a plane through the axis. [Finite elements](antsolve/solvers/axial/_meridian.py)
fill both the air and the sleeve, with a region of complex coordinate
stretching outside the physical model. Local elimination passes each
group of cells' boundary response to its parent. The first solve and
the reverse pass use the same [ordering](antsolve/solvers/axial/_fronts.py).

The [feed](antsolve/solvers/axial/_feed.py) pairs current and voltage by
work, including the source's own field for an air gap. A continuous
voltage span uses the difference between the fields on the two faces
of the tube. Dielectric heat comes from the internal field. The
[radiation calculation](antsolve/solvers/axial/_radiation.py) projects
the surrounding vacuum field onto outgoing waves. These independent
measurements allow a power check. No external mesher or compiler is needed.

## Coaxial monopole

The [monopole method](docs/coaxial-feed.md) keeps the coaxial aperture
as the last interface in the axial solve. A [line operator](antsolve/solvers/axial/_coax.py)
separates the uniform TEM current from the evanescent radial modes.
It matches the field across the opening and applies the reference-plane
translation. For a [finite disk](antsolve/solvers/axial/_monopole.py) the
upper and lower vacuum grids share a trace from the rim outwards. The
far field uses the full complex phase across both half-spaces.

## Uniform two-wire lines

[DefaultSolver.line_parameters](docs/line-parameters.md) uses a two-dimensional
electrostatic solve for the differential mode. The [cross section](antsolve/solvers/coated/_section.py)
combines an exact bipolar solution in air with the change in angular
moments on two circular jackets. The result is a set of per-unit-length
parameters. It cannot be substituted for the geometry of a radiating
feed line. The full-wave [propagation study](experiments/lab/guided/README.md)
is a separate test of this approximation.

The surface, axial and line solvers share [physical constants and input
checks](antsolve/solvers/_conventions.py). Neither compiler-free solver
imports the surface implementation. [Refinement comparisons](antsolve/solvers/refinement.py)
take scalar observations from any solver, detach them and compare
successive resolutions. They do not change the mesh or re-run a solve.

## What ships

The [package definition](pyproject.toml) selects only `antsolve` and its subpackages. Python dependencies are NumPy and PyTorch. The wheel contains the library, C++17 sources for the optional surface calculation and distribution metadata. On Linux and macOS only that calculation invokes a compiler, in a private temporary directory. The source archive adds guides, two serializations of a simple dipole and [runnable examples](examples/README.md). Development tests, comparison archives and research extensions require the repository.

| Location | Responsibility |
| --- | --- |
| [antsolve](antsolve/) | Public Python API, NEC interpretation, execution and file adaptation |
| [antsolve/design](antsolve/design/) | Physical points, oriented conductors, voltage terminals, reusable mesh, bound tensor result and optional diagnostics |
| [antsolve/solvers](antsolve/solvers/) | Selection, deck and physical adapters, numerical wire methods, couplings and saved operators |
| [antsolve/kernels](antsolve/kernels/) | Tensor operations, wire and surface operators, drives, fields, quadrature and ground tables |
| [antsolve/ngf](antsolve/ngf/) | Native saved-system codec, symmetry, factor conversions and file-specific records |
| [antsolve/listing](antsolve/listing/) | Explicit geometry, structure, solution and field layouts |
| [tests](tests/) | Offline product tests, architecture checks, evidence readers and opt-in native drivers |
| [compatibility](compatibility/) | Reproducible historical builds, source inventories, independent report readers, acceptance and qualification |
| [benchmarks](benchmarks/), [experiments](experiments/), [research](research/) | Example inputs, original prototypes, measurements and feasibility notes |
| [docs](docs/) | Supported behavior, engineering decisions, validation and evidence by phase |

Keep the two sides of the comparison independent. Production code never imports a research package or uses a second solver on failure. Readers in `compatibility` parse the original text and file records. The test harness sits outside both paths.

## Data flow

```text
deck bytes ──► cards ──► ordered Program ──► execute ──► Result or GreenResult
                             │                  │                    │
                 connected geometry       System + Plan            ├──► host measurements
                 execution schedule       factors + drives         ├──► NEC listing
                 file dependencies        fields                   └──► WG, PL, GE products

points + wires + voltage ──► mesh_for ──► solve ──► design.Solution ──► tensor measurements
                      live dimensions ─────┘               └───────► optional diagnostics
```

1. [cards.py](antsolve/cards.py) reads fixed-column `fixed-bz` or free-field `free` input. Each card retains its raw record and line number. `Program.source` keeps the original bytes. Choose the reader explicitly. A blank or a column shift can change the antenna.
2. [structure.py](antsolve/structure.py) expands declarations and transformations in order. At each `GE` it resolves connections, symmetry, patch subdivisions and segment numbering once. `Program.structures` includes geometry-only jobs. A [Model](antsolve/model.py) represents physical geometry. A solved action's model adds the effective frequency, medium, loading and excitation.
3. [program.py](antsolve/program.py) turns the deck into immutable [requests](antsolve/requests.py). Each `Execution` carries the original trigger, job and ordinal, frequency step, source and network state, requested grids and print selections. `frequency_header`, `matrix_setup` and `new_solution` are independent decisions. An echoed card may schedule no action. One card may schedule many.
4. [backend.py](antsolve/backend.py) executes that sequence. [system.py](antsolve/system.py) selects an active wire plan, builds a dense operator or extends a saved one, and owns its factors. The drive path handles voltage sources, [networks](docs/networks.md), [plane waves](docs/incident-kernel.md) and [discontinuities](docs/discontinuity.md). [observations.py](antsolve/observations.py) evaluates selected fields. Sweep summaries accumulate scalar measurements or a small port matrix.
5. [results.py](antsolve/results.py) represents unrounded quantities. Host arrays are detached and backed by immutable bytes. Several actions can share a `Solution`. A save returns a `GreenResult` without manufacturing currents. [api.py](antsolve/api.py) collects actions into `Run` for repeat access.
6. [writer.py](antsolve/writer.py) matches actions to cards, preserving order and echoes even when there is no solve. [products.py](antsolve/products.py) handles file lifetimes on the same stream. The in-memory API supplies byte buffers. The [file adapter](antsolve/files.py) stages temporary files. Neither presentation path constructs a new operator.

## Public boundary

Use [`antsolve.design.solve`](antsolve/design/solver.py) for an antenna built in Python. The [compiler](antsolve/design/mesh.py) derives topology from the identity of shared points and associates each segment with a named leg or the drive. It passes the physical dimensions to `Plan.geometry` as live tensors. The bound solution keeps current coefficients, geometry, source, ground and frequency together. Its public physical snapshot is detached. Rebuild the live points for each geometry step. Keep the mesh fixed across the step and check its adequacy separately.

Each solve validates the [layout](antsolve/design/physical.py) once. That layout provides both the live tensors and the scalar coordinates for the snapshot. The physical routes remain independent of the ordering of numerical spans. `Mesh.subdivide` produces a new set of cuts without reading the antenna. [Diagnostics](antsolve/design/diagnostics.py) consume bound solutions. The [wire API review](docs/wire-review.md) explains why automatic mesh selection stays with the research client.

`antsolve.design.Wire` and `antsolve.design.Solution` belong to that namespace. The deck types remain at the package root. The wire API can import the low-level model and kernels. The interpreter and kernels have no dependency on the design API. The [complete-pattern tests](tests/test_design_api.py) compare the two routes on a dipole and Yagi with corresponding drive spans.

Use `simulate(data, …)` for a complete deck. `run.actions` includes every physical action, `run.results` only solved or observed results, and `run.saves` only saves. Use `run.listing` for the selected layout and `run.render(layout=…)` for a different layout. `run.artifacts` maps native names to the final bytes in that simulated process. These projections are lazy and may surface a formatting or encoding error separately from a successful solve.

Use `parse_program(data, …)` followed by `execute(program, …)` to work one action at a time. A new iterator starts a separate simulation. The program holds the complete schedule. The iterator keeps the active operator and currents, the most recent saved system when needed and the current summaries. A caller can retain selected results without retaining the entire sweep.

`wire_plan(program, index=…)` resolves a single ordinary voltage-driven wire calculation for tensor work. It checks the same program-wide ground table constraints as `execute`, passes `KH` and refuses operations that need a circuit solve, an alternate drive, saved factors or a patch operator.

`read_grid(path)` and `read_green(payload)` import an explicitly supplied ground table or saved system. Public data classes describe observations and interpretation. A hand-constructed `Model` alone lacks card history, restart choices, print selections and file dependencies. Use the program boundary for deck compatibility. See [geometry derivatives](docs/gradients.md) for the lower-level tensor path.

## State and invalidation

NEC card grouping and the earliest required recomputation are separate. For example, an `XQ` cut can leave a source group open, and a later near-field request can be pending through a frequency change. The [control-order probes](compatibility/sequences/README.md) exercise these transitions. The interpreter owns the policy. The executor checks identities before reuse.

| Change | State consequence |
| --- | --- |
| Print flags, pattern grid, near samples or second medium for field projection | Reuse existing solution when the schedule permits. Recompute requested observations only. |
| New voltage or incidence, changed external circuit | Reuse compatible structural factors. Recompute the drive and currents. |
| New frequency, loading, integration cutoff, EK or electrical ground | Follow the scheduled restart and rebuild affected factors. Even identical numeric frequencies can need separate printed entries. |
| Geometry changes | Resolve topology and numbering first. Use a new structural system. |
| `WG` | Save the current single-frequency operator and context. Keep a full matrix beyond factorization only when a later save can need it. |
| `GF` | Consume the named producer in the program or the explicitly supplied file. Preserve the stored block. Use a Schur complement for added unknowns, changed bases and replaced patch constraints. |
| `NX` | Start a new job. A saved system, live ground grid and plot-file connection can persist. NEC2DX also retains a previous fill's kernel settings for near fields in one [unextended GF case](docs/ngf.md#restart-behavior). |
| End of execution | No hidden process-global cache or file lookup carries into another call. |

The [reuse checks](docs/review-numerics.md) compare 282 resolved actions against fresh solves. Scope these identities to one execution. Two externally supplied saved systems can have identical continuation models and different loads.

The structural identity includes the job, source-free physical model and integration cutoff. The solution identity adds source, network and wave state. Active factor objects implement a small [solve protocol](antsolve/kernels/extension.py). Dense factors, imported factors and an extension all consume right-hand sides in physical order. A saved system is bound to its own frequency, geometry and historical file dialect. A change in display layout cannot change the physics or file encoding.

[GN 2](docs/ground-lifetime.md) uses one active Sommerfeld grid with the historical complex-permittivity test. A `GF` containing a grid can replace it. The implementation checks the requested media before yielding the first action. The normal deck path generates its own grid. The paired qualification process runs the original generator separately for the reference.

## Numerical contract

* Use CPU `float64` and `complex128`. Allocate on the CPU explicitly, including [ground tables and saved factors](docs/review-api.md#what-the-review-changed). Leave the caller’s PyTorch device context intact across yields. The wire basis, integration decisions, image terms and [independently rounded constants](antsolve/kernels/profile.py) follow the pinned NEC-2 profiles. Double precision avoids introducing a second precision policy while testing historical conventions. Report precision is a later decision.
* Physical coordinates and radii are in metres. `Model.f` and `result.frequency_mhz` are in MHz. `Plan.geometry(frequency_hz=…)` takes Hz. Segment geometry in a solution is divided by wavelength. Angles in the public grids are degrees. Tensor far-field angles are radians.
* The dense system uses observation rows and expansion columns. Wire unknowns precede tangential patch pairs. Expansion coefficients are projected to physical segment currents in A and surface current density in A/m. Input port currents include the external network. A terminal's wire current can differ. Accepted power is the sum of ½ Re(V I*) over source ports. Radiated power subtracts wire and network losses. The [historical report](docs/signed-power.md) preserves signed values even in a passive calculation with negative total power. Incident-wave results have no transmitter power budget.
* Ordinary far fields are complex `rE` in V. `RP 1` returns the propagated cylindrical observation in V/m. Near electric and magnetic fields use Cartesian V/m and A/m. Magnitude, phase, polarization, normalization and printed gain floors are derived quantities.

The [PyTorch plan](antsolve/kernels/wire.py) accepts continuous geometry overrides for a fixed resolved wire topology. Its output tensors can carry gradients. Feed ordinals, contact classes, segmentation and EK end choices are discrete. Validate new geometry in eager execution. Changing a differentiable input requires a fresh graph for affected quantities. Serialized operators are fixed with respect to the geometry that produced them. Keep geometry and solved currents paired when projecting fields. The [Yagi check](docs/gradients.md) and [memory measurements](docs/review-tensors.md#peak-process-memory) are developer experiments.

## Failure, cost and verification

An invalid deck raises `DeckError`. An unimplemented combination raises `Unsupported`, a subclass of `DeckError`. Both retain source context where available, including after transfer through a worker pool. Invalid arguments and imported files can raise `ValueError`. Numerical failures raise `ArithmeticError`. A streamed consumer can receive valid earlier actions before a later numerical failure. The file adapter finishes all processing before exposing final names. It refuses to overwrite and attempts rollback on a publication error. This requires hard-link support and provides no crash-atomic multi-file transaction.

A complex128 dense matrix alone takes 16 N² bytes. At the present limit of 4,096 unknowns that is 256 MiB before factors, assembly and scratch. Ordinary wire assembly uses 64-row tiles and field projection uses 128-sample batches. The mixed saved-system path can temporarily assemble the full extended operator to form its new blocks. A single observation grid and the schedule still occupy memory even when results are streamed. See the [measured review](docs/architecture-review.md#memory-and-ownership).

Run `make test-backend` for the product and offline acceptance checks. `make wheel` verifies package contents, the standalone example and ten decks in isolation. With the local reference archive, [`make check-compatibility`](compatibility/acceptance/check.md) builds one wheel and checks individual outcomes in the development suites and three public replays against `compatibility-dev6`. Use the [comparison rules](compatibility/acceptance/criteria.md), [replay](compatibility/acceptance/README.md) and [qualification protocol](compatibility/acceptance/qualification.md) for evidence. The [physics research log](compatibility/validation/log.md) remains separate.
