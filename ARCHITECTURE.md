# Antsolve architecture

A [deck](docs/backend.md) is an ordered program with jobs, observations
and file effects. A [wire design](docs/design.md) is a physical layout
with live dimensions and a source. The deck produces durable results and
a listing. The design keeps the PyTorch graph for derivatives.

[`DefaultSolver` and `NEC2`](antsolve/solvers/api.py) implement the same
four operations for these inputs. Use the [solver guide](docs/solver-interface.md)
for method selection and the [numerical comparisons](docs/validation.md)
for evidence about each method.

| Operation | Input | Output |
| --- | --- | --- |
| `simulate` | A deck as text or bytes | A `Run` with results, lazy listing and ancillary files |
| `execute` | An interpreted `Program` | An iterator over solves and saves |
| `read_green` | Bytes from a saved job | A method-checked `SavedGreen` for continuing a program |
| `solve` | Named conductors, a voltage span and a frequency or sweep | A tensor `Solution` on the supplied or initial cuts |

## Data flow

```text
deck bytes ──► cards ──► ordered Program ──► execute ──► Result or GreenResult
                             │                  │                    │
                 connected geometry       prepared system          ├──► host measurements
                 execution schedule       factors + drives         ├──► NEC listing
                 file dependencies        fields                   └──► WG, PL, GE products

points + wires + voltage ──► mesh_for ──► solve ──► design.Solution ──► tensor measurements
                      live dimensions ─────┘               └───────► optional diagnostics
```

1. [Cards](antsolve/cards.py) retain the source records and line numbers.
   [Structure construction](antsolve/structure.py) applies declarations
   and transforms in order. At `GE` it resolves connections, symmetry,
   patch subdivisions and numbering. `Program.structures` includes
   geometry-only jobs.
2. The [interpreter](antsolve/program.py) turns cards into immutable
   [requests](antsolve/requests.py). Each `Execution` carries its trigger,
   frequency, drive, circuit, grids and print selections. `frequency_header`,
   `matrix_setup` and `new_solution` are independent decisions. An echoed
   card may trigger many actions or none.
3. The [scheduler](antsolve/backend.py) advances through those actions.
   On the original cuts, `NEC2` uses the [historical system](antsolve/system.py).
   The default solver and subdivided NEC-2 jobs use the
   [wire adapter](antsolve/solvers/deck.py). Both supply the scheduler
   with preparation, excitation and save operations.
4. The [observation layer](antsolve/observations.py) selects grids and
   units. [Results](antsolve/results.py) contain unrounded quantities
   backed by immutable bytes. Several actions can share a solution.
   A `GreenResult` carries a save without requiring a source. The
   [collector](antsolve/api.py) keeps all actions in a `Run`.
5. The [writer](antsolve/writer.py) matches actions to triggers and
   renders either layout. [File products](antsolve/products.py) follow
   the same stream. Rendering a listing or a plot never repeats a solve.

For a Python design, [physical layout](antsolve/design/physical.py)
provides both live tensors and the detached snapshot. The [mesh](antsolve/design/mesh.py)
uses shared point identity for joints and associates each segment with a
named leg or drive. Rebuild live points at each optimization step and
keep the mesh fixed. A [bound solution](antsolve/design/solver.py) keeps
geometry, source, ground, frequency and field operations together.
[Diagnostics](antsolve/design/diagnostics.py) consume these measurements.
The deck interpreter and kernels have no dependency on the design API.

The layout names each part. The mesh then states how each one is
modelled. `mesh_for(..., round_orders=...)` marks named wires as full
circular surfaces with a chosen angular order, and the rest stay
sinusoidal wires. The default `solve` reads that explicit mesh and
bridges the named parts to the surface calculation. Wires, round
conductors and dielectric solids react on one another in a single
physical solve, so every current shares one phase reference and each
reciprocal reaction keeps its sign. The measurements on the `Solution`
are the same for both kinds of mesh.

Limits apply. Every round wire needs explicit choices. `optimize_mesh`
and `compile_mesh` reject a mesh with `round_orders`, so refine round
surfaces by raising counts and orders yourself. The surface calculation
runs on the CPU.
[`examples/trim_installed.py`](examples/trim_installed.py) uses one
drawing with two meshes.

## Prepare, excite and measure

The [wire problem](antsolve/solvers/problem.py) describes points, radii,
oriented legs, cuts and measurement locations. Resolve sources and
loads onto **physical intervals** before subdivision. The number of
requested samples can differ from the number of unknowns. For example,
the alternative basis in the checkout’s `tests/test_solver_basis.py`
returns 21 current samples from 20 unknowns.

1. **Prepare** the operator at a fixed frequency, geometry, mesh and
   conditions. The method owns its basis, integration, reusable
   factors and field projections. It may batch frequencies internally.
2. **Excite** it with voltages, a discontinuity source or an incident
   field. The [circuit calculation](antsolve/networks.py) uses the
   method’s terminal responses to construct an admittance matrix in
   siemens. It owns terminal ordering, floating voltages, diagnostics
   and loss. Check Kirchhoff’s law with the final conductor currents.
3. **Measure** currents, charge, power and fields from that particular
   response. Additional directions reuse the response. A new drive can
   reuse the factors and needs a new response.

For a uniform voltage, distribute the drive and recover the source
current with the same length fractions. Antsolve integrates mean
current on each piece. NEC-2 samples the piece center. A current row
always samples the original segment center, averaging the two traces
if a split lands exactly there. A [series load](docs/series-loads.md)
still acts once over the original span. The [load selector](antsolve/kernels/loads.py)
resolves `LD` on original segments for the parser, both calculations and
the overlap warning. After `GF`, tagged selections and “all” count only
new segments. An explicit untagged range keeps absolute numbering.
Port power uses peak phasors
and includes any external circuit, so source current can differ from
wire current. The [power diagnostic](docs/diagnostics.md) independently
integrates outgoing fields.

## State and invalidation

The interpreter owns the card grouping and restart rules. The scheduler
checks structural identity before reuse, including the job, source-free
model, `EK` and `KH` settings and whether they were explicit. Reusing
a solution also requires matching voltages, source kind, network and
incidence.

| Change | State consequence |
| --- | --- |
| Print flags, pattern grid, near samples or second medium for field projection | Reuse existing solution when the schedule permits. Recompute requested observations only. |
| New voltage or incidence, changed external circuit | Reuse compatible structural factors. Recompute the drive and currents. |
| New frequency, loading, integration cutoff, EK or electrical ground | Follow the scheduled restart and rebuild affected factors. Even identical numeric frequencies can need separate printed entries. |
| Geometry changes | Resolve topology and numbering first. Use a new structural system. |
| `WG` | Save a single-frequency operator and context. The historical backend writes native files. The shared wire solver saves the pivoted factors and effective kernel settings. |
| `GF` | Read an earlier save in the program or a supplied file. Reuse the stored factor where possible. A Schur complement handles added unknowns and replaced constraints. A changed wire kernel requires a new factor. |
| `NX` | Start a new job. A saved system, live ground grid and plot-file connection can persist. NEC2DX also retains a previous fill's kernel settings for near fields in one [unextended GF case](docs/ngf.md#restart-behavior). |

Each call owns its working state. Dense, imported and extended factors
accept right-hand sides in physical order through the same
[solve protocol](antsolve/kernels/extension.py). The [checkpoint version](antsolve/solvers/checkpoint.py)
identifies the saved equation. Native files use the [NEC-2 codec](antsolve/ngf/).
A [Sommerfeld table](docs/somnec.md#table-lifetime) can persist across
jobs or be replaced by `GF`. The program checks media before the first
action. The checkout’s `tests/test_review_numerics.py` compares reuse with fresh solves.

## Numerical methods

Use CPU `float64` and `complex128`. Preserve the caller’s device context
across yields. Physical dimensions use metres. `Model.f` and report
frequencies use MHz. Python wire inputs and `Plan.geometry` frequency
overrides use Hz. Deck angles and the design methods’ azimuth and
elevation use degrees. The low-level wire kernel takes θ and φ in
radians, with θ measured from +z. See [units and field conventions](docs/numerics.md).

* **Wire and patch operators.** [Compatibility kernels](antsolve/kernels/)
  retain the original constants and point tests. The default
  [wire assembly](antsolve/solvers/integrals/assembly.py) combines nine
  local reactions per interval pair, ground terms, junction charge and
  a [finite-radius correction](antsolve/solvers/integrals/cylinder.py).
  It projects onto [sinusoidal tests](antsolve/solvers/sinusoidal.py).
  [Block assembly](antsolve/solvers/integrals/blocked.py) applies the basis
  on both sides of each block, including functions that cross its edges.
  The final dense operator and saved equation stay the same. Both
  methods use magnetic tests for [patches](docs/surfaces.md).
  Eligible large wire assemblies with fixed Sommerfeld soil use compiled CPU
  loops with up to six threads, within PyTorch's thread count and the
  process's CPU affinity. The solver leaves PyTorch's thread setting alone.
  These loops compile on first use in each process and have no persistent
  cache.
* **Three-dimensional surfaces.** An explicit call to
  [`prepare_surfaces`](docs/assemblies.md) fixes geometry and drive
  regions at one frequency. The [assembly](antsolve/solvers/joint/assembly.py)
  dispatches integrals for tubes, metal meshes and dielectric boundaries.
  A [bond](antsolve/solvers/joint/bond.py) joins the metal mesh itself.
  The [system](antsolve/solvers/joint/_system.py) stores one direction
  of each reciprocal interaction. Reversing a reaction transposes it
  and changes sign at each magnetic-current end. The
  [prepared solve](antsolve/solvers/joint/solve.py) reuses unchanged
  interactions. [Derivatives](antsolve/solvers/joint/gradients.py)
  recompute partials for each interacting pair. The
  [roof mesh](antsolve/solvers/joint/roof.py) supplies two or three
  voltage bands on one conductor. The [coax circuit](antsolve/solvers/joint/coax.py)
  uses the exterior admittance to find the drives consistent with the
  interior TEM line, bond and optional choke. A change to those loads
  can reuse the prepared mesh and admittance at fixed frequency.
* **Rotational symmetry.** [Axial finite elements](antsolve/solvers/axial/_meridian.py)
  solve for azimuthal magnetic field in a plane through a dipole or
  monopole. The [feed](antsolve/solvers/axial/_feed.py) pairs current
  and voltage by work. [Coaxial matching](antsolve/solvers/axial/_coax.py)
  separates the TEM current from evanescent modes at the aperture.
* **Uniform lines.** A [two-dimensional calculation](antsolve/solvers/coated/_section.py)
  gives differential parameters per unit length. To include feed-line
  radiation, solve for currents on [both conductors](docs/insulated-doublet.md).

The surface, axial and line methods share [conventions](antsolve/solvers/_conventions.py).
Numba compiles the three-dimensional surface kernels for the CPU on first
use and caches them between runs where possible. Ordinary wire solves do
not initialize these kernels. `tests/test_solver_architecture.py` checks
imports, solver signatures and dependencies.

Numba can reuse stale machine code after an edit to an imported helper.
When developing the surface kernels, use a fresh `NUMBA_CACHE_DIR` for
each revision or clear `antsolve/solvers/joint/_kernels/__pycache__`
if you use the default in-tree cache.

## Failure, cost and verification

Invalid decks raise `DeckError`. Unsupported cases raise its subclass
`Unsupported` with source context. An invalid argument or imported file
can raise `ValueError`. A later numerical `ArithmeticError` can follow
successful streamed results. No solver switches methods on failure.
The [file adapter](antsolve/files.py) stages output before publishing
names. It refuses overwrites, needs hard links and attempts rollback on
error. A crash can still leave a partial set of files.

Streaming keeps the schedule, active factors and response, required
saves, current summaries and the current action’s observation grids. A dense
complex matrix alone takes 16 N² bytes. At 4,096 unknowns that is
256 MiB before factors, assembly, other arrays and autograd history.
The [matrix budget](docs/solver-interface.md#how-the-default-solver-integrates-the-field)
applies to individual arrays. Joining wires can retire old end intervals,
so the restart matrix can be larger than the operator on the final mesh.

Run `make test-backend` for both public interfaces. The [release guide](docs/release.md)
covers installed examples, package contents and the
[historical replay](docs/qualification.md). The checkout includes
`tests/fixtures/README.md` with sources for the expected results.
