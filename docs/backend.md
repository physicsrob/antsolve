# Antsolve antenna simulation backend

Antsolve runs a subset of NEC-2 wire, surface and mixed antenna programs on the CPU. It accepts free-field NEC2DX decks and fixed-column January 1981 decks, solves in double precision with PyTorch, returns unrounded numerical results and writes ordered NEC-2 reports. The [command line](cli.md) and Python calls use the same interpreter and report writer.

For an antenna built from physical dimensions, see the [installed wire API](design.md). It supports differentiable geometry, separate feed conductors and a fixed mesh. This guide covers the historical program interface.

`Run` and each streamed action carry the solver name and subdivision counts. `simulate(deck)` gives `run.solver == "default"` and `run.subdivisions == 1`. `DefaultSolver().simulate(deck)` runs the same calculation. Use `antsolve.compat.simulate(deck)`, `NEC2().simulate(deck)` or `antsolve --compat` to reproduce a historical deck. The [two solvers](solver-interface.md) share the scheduler, result types and writer.

## Install and solve a dipole

Install from the repository with `python -m pip install .` in an environment with Python 3.10 or newer. The runtime uses PyTorch and NumPy. The Fortran reconstructions, PyNEC and the research packages are separate development tools.

```python
from antsolve import simulate

run = simulate("""CE 0.5 m centre-fed dipole in free space
GW 1 21 0 0 -0.25 0 0 0.25 0.001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1 0
RP 0 181 1 1000 0 0 1 0
EN
""")
result, = run.results
port, = result.solution.ports
scan, = result.observations
print(result.frequency_mhz, port.impedance, scan.pattern.total_db.max())
print(run.listing)
```

Expect approximately **85.0002 + j49.3462 Ω** at segment 11 and **2.18 dBi** peak power gain. The frequency printed in the listing has fewer digits than the frequency used for the solve. Use `simulate(path.read_bytes(), dialect="fixed-bz")` to preserve fixed columns. A string argument is deck text, never a file name.

The file adapter also accepts a deck on standard input with `-` and writes to standard output by default. In a checkout, try

```sh
antsolve examples/half.nec -o half.out
python -m antsolve --dialect fixed-bz examples/half-fixed.nec -o half-fixed.out
```

Input dialects and output layouts are independent. Choose them explicitly when mixing profiles. A report can be rendered again with `run.render(layout="nec1981")` without repeating the numerical work.

| Input dialect | Interpretation | Default layout |
| --- | --- | --- |
| `free` | NEC2DX free fields, including collapsed comma/space separators and an optional `!` tail on numerical records | `nec2d` |
| `fixed-bz` | January 1981 I3 geometry tag, uppercase labels, blank-as-zero editing, implied decimal positions | `nec1981` |

## Program and results

`parse_program(data, dialect=…, green=…)` retains the source bytes, cards, line numbers, connected structures and ordered executions. `program.structures[job - 1]` describes geometry at `GE`, including jobs that end without any calculation. A frequency or incidence sweep can produce several actions from one card. Repeated observations can share a solution and a new drive can reuse a factorization.

`simulate` collects the full stream. `run.actions` is the chronological tuple of `Result` and `GreenResult` records. `run.results` selects just the ordinary results and `run.saves` selects the saves. A geometry-only job has no actions. `result.execution` identifies the job, trigger, frequency step and active excitation. Rendering and file projection use the recorded actions without repeating numerical work.

If a job promises a report and side files, read both `run.listing` and `run.artifacts` before marking it complete. Rendering is lazy. For example, a six-digit wire tag can fit the input and solve successfully, then overflow a report column. The [API review](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/review-api.md) covers this failure and the command’s staged file output.

`parse_program` and `simulate` accept `max_actions=` to limit the entire
deck, including repeated requests and `NX` jobs. The default is 1,000,000.
Pass a positive integer to change it, or `None` to lift the aggregate
limit. The parser still limits a single frequency and incidence sweep
to 100,000 actions. It checks each group before expanding it. Field
samples within an observation do not count as separate actions.

For a large sweep, iterate over `execute(program)`. This keeps one active system and the requested fields for the current step. In this example the input is a single dipole job with no saved files.

```python
from pathlib import Path
from antsolve import execute, parse_program

deck = Path("examples/half.nec").read_bytes()
program = parse_program(deck.replace(b"FR 0 1 0 0 299.792458 0.0", b"FR 0 3 0 0 290 5"))
for action in execute(program):
    print(action.frequency_mhz, action.impedances[0])
```

### Use a wire calculation in PyTorch

The low-level `antsolve.compat.wire_plan` returns a historical tensor plan. It preserves the active voltage drives, geometry, loads, `EK`, `KH` and ground settings. The original `antsolve.wire_plan` name remains available and emits a `DeprecationWarning`. For a sweep or multiple actions, select an explicit zero-based `index` in `program.executions`. For default geometry derivatives use [`antsolve.design.solve`](design.md).

```python
from pathlib import Path
from antsolve import parse_program
from antsolve.compat import wire_plan

dipole = parse_program(Path("examples/half.nec").read_bytes())
plan = wire_plan(dipole)
matrix, rhs, coefficients, (a, b, c) = plan.solve()
feed = plan.feeds[0]
print((plan.voltage[feed] / (a + c)[feed]).item())
```

The solve returns the system matrix, right-hand side, expansion coefficients and the three current coefficients. The centre current in amperes is `a + c`. Use `(a + c)[..., feed]` for a batch. Keep all three full current arrays for field calculations. The tensor feed indices are zero-based.

`plan.solve(voltage=…, loads=…)` accepts complete per-segment arrays of volts and ohms. Each supplied array replaces the corresponding deck values. Its last dimension must equal `plan.n`, even for one feed. For example, double the voltage at every declared feed with `plan.solve(voltage=2 * plan.voltage)`. An undriven segment has zero applied voltage. Leading batch dimensions broadcast.

`plan.field(g, (a, b, c), theta, phi)` takes paired angles in radians. It returns two complex `rE` arrays in volts, with observations on the last axis. A scalar angle pair produces one observation per solution. Use the exact `g` from `plan.solve(g)` when projecting its currents. Two designs can have the same shape, so an accidental exchange can [silently change gain](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/review-tensors.md#keep-currents-with-their-geometry). Keep symmetric copies tied to the same parameters for optimization. Expand the copies into explicit wires first for independent changes. See the [input checks](gradients.md#fixed-topology-input-checks) and [two-frequency derivative example](gradients.md#differentiate-a-dipole-at-two-frequencies).

Use `execute` for networks, saved systems, mixed surfaces, incident waves or discontinuity drives. The adapter rejects these cases because their currents require additional equations or a different excitation. `Plan(model)` is a low-level constructor for callers supplying their own model. A model alone omits the execution's `KH` and circuit state. See [the tensor checks](gradients.md) for differentiating with respect to geometry.

### Read unrounded quantities

| Access | Meaning |
| --- | --- |
| `result.frequency_mhz`, `result.impedances` | Frequency in MHz and complex input impedances in Ω, in source order |
| `result.solution.currents` and `.charge` | One complex center current in A and charge in C/m per segment, including rows omitted from the report |
| `result.solution.patch_currents` | One Cartesian complex surface current density in A/m per patch, shape `(m, 3)`. A wire-only case has shape `(0, 3)`. |
| `result.solution.ports` and `.terminals` | Source and network-connection phasors. Source current includes the external circuit. A terminal reports the conductor current. |
| `result.solution.accepted`, `.loss`, `.network_loss` and `.radiated` | Signed power in W. Incident waves have no voltage ports and return `None` for accepted and radiated power. |
| `result.solution.network_pivots` | Ordered pairs of elimination step and squared pivot magnitude for small [network pivots](network-pivots.md) |
| `result.solution.geometry` | Wire centers, lengths and radii divided by wavelength. `wavelength` is in metres. `result.execution.model` retains the physical wire and patch geometry. |
| `result.execution.incident` | Active plane wave, with polarization and angles in degrees. Voltage drives have `None`. |
| `result.observations` | Ordered field requests with `grid`, `points`, complex `values` and an optional `pattern` |
| `result.coupling`, `result.impedance_sweep`, `result.receiving` | [Coupling](coupling.md), impedance or receiving summary on the completing solve. Earlier results still carry their own currents. |
| `result.solution.asymmetry`, `.kcl_error` | Optional [admittance diagnostic](networks.md) and dimensionless current residual at floating network nodes |

Check the [signed power budget](signed-power.md) before comparing gain or optimizing a design. NEC-2 can produce negative total input or radiated power even for a passive model. Treat this as a warning about the model or its numerical resolution. A dB floor or a printed efficiency of 100% can hide it.

Deck, segment and patch identifiers start at one. Python arrays start at zero. Results are read-only host data. Geometry derivatives use the lower-level [wire plan](gradients.md) with tensor inputs. Changing topology, segment count or a selected integration branch can invalidate a local derivative. The deck parser, report formatter and upper-level result arrays do not carry a PyTorch computation graph.

### Field requests

* `RP 0` returns (θ, φ) in degrees and complex (rEθ, rEφ) in V. The optional observation distance affects the printed field. `pattern` gives component gains, total gain, axial ratio, tilt and polarization sense. When requested it includes average power gain, solid angle, the normalization factor and normalized dB levels. [Normalized tables](normalized-reports.md) can use a different polarization component from the one printed alongside the angular grid.
* [`RP 1`](ground-wave-kernel.md) returns (ρ in m, φ in degrees, z in m) and complex (Eθ, Eφ, Er) in V/m at the observation point, including propagation phase. Height varies fastest. It has no gain pattern.
* `RP 2–6` use the angular conventions of `RP 0` and support the historical [two-media ground and radial screen rules](terrain.md). An averaging flag of 2 omits the ordinary angular rows on a two-dimensional grid. The Python result retains the samples.
* `NE` and `NH` return (x, y, z) in metres and complex Cartesian components in V/m or A/m. Mode 0 takes Cartesian coordinates with X varying fastest. Mode 1 takes (radius in m, φ in degrees, θ in degrees), radius first. Zero-sized grids produce empty arrays with three columns. The input profile determines the historical [magnetic-field convention over Sommerfeld ground](ground.md#near-fields).

### Try ground and surface models

From the checkout the following examples run a horizontal dipole above lossy soil and two wires attached to a cylinder.

```python
from pathlib import Path
from antsolve.compat import simulate

ground, = simulate(Path("tests/fixtures/free/horizontal_g2.nec").read_bytes()).results
print(ground.impedances[0])  # about 49.7710 - j15.5037 ohms

drives = simulate(Path("tests/fixtures/public/guide06.nec").read_bytes()).results
print(drives[0].solution.patch_currents.shape)  # (56, 3)
print(drives[1].coupling[0].db)  # about -13.709 dB
```

`GN 2` [generates a Sommerfeld table](somnec.md) for the first requested medium. To supply a native double-precision file, call `simulate(data, ground_table=read_grid(path))` or pass `--ground-table PATH`. The same grid lives across frequencies and `NX` jobs until a `GF` loads an embedded one. A relative complex-permittivity mismatch of 0.001 or more fails preflight. See [table lifetime](ground-lifetime.md) for narrow sweeps and negative conductivity.

### Saved systems and external outputs

In Python, `run.artifacts` maps output names to bytes. It includes requested empty files. A [WG save](ngf.md) uses `fort.20` in the fixed reader and `NGF2D.NEC` in the free reader. A later `GF` can read that file across `NX`. The following example restarts guide 10 in a separate call.

```python
from pathlib import Path
from antsolve.compat import read_green, simulate

deck = Path("tests/fixtures/public/guide10.nec").read_bytes()
first, second = deck.split(b"NX\n")
source = simulate(first + b"EN\n")
saved = read_green(source.artifacts["NGF2D.NEC"])
continuation = simulate(second, green=saved)
result, = continuation.results
print(result.added_unknowns, result.impedances[0])  # 12, about 93.274 + j18.995 ohms
```

On grounded continuations repeat `GE 1` to retain the image connection. The [restart notes](ngf.md#restart-behavior) explain how a different `GE` can change the currents while retaining the original operator. In a new process pass `--green-file PATH` to the command. Only the two documented GNU binary formats are supported.

The free reader supports [PL and GE file records](plots.md). A `PL` opens `PLTDAT.NEC`. A geometry dump before the first `PL` uses `fort.8`. These names and encodings depend on the input dialect. Choosing a different listing layout leaves them intact.

The command stages files beside the report, or in the working directory for standard output. Set `--artifact-dir DIR` to use an existing directory for side files. It refuses existing names and requires hard links for file publication. Python exposes all outputs in memory and never looks up a file by its historical name.

### Process workers

Local worker pools can return a complete `Run`, individual `Result` objects or just the values of interest. [Process tests](../tests/test_process_boundaries.py) check that invalid decks return a typed exception and leave the worker available. Result records preserve their read-only arrays and shared solutions. Bare arrays sent separately follow NumPy’s serialization rules. A transferred `Run` retains its previously rendered listing and file bytes. Unrequested products stay lazy. Use the same Python environment on each side and keep NEC inputs, reports and explicit file bytes for long-term storage.

## Current scope

For **bent round conductors, open reflectors and dielectric objects**,
see the [surface calculation in Python](assemblies.md) and its
[insulation](insulated-doublet.md) and [ground options](feeder-site.md).
A separate [straight dipole calculation](insulation.md)
supports a physical gap and a finite insulating jacket.
Both take explicit geometry and have their own source conventions.
The card support below applies to the NEC-2 interface.

These capabilities depend on options and combinations. See the [phase report](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/phase3.md) for measured coverage.

* The interpreter handles `CM CE`, straight and tapered `GW GC`, `GA` arcs, free-field `GH` helices, `GS GM GR GX` wire transforms, `GE`, [surface construction](surfaces.md), [`FR` sweeps](frequency-cards.md), `NX` and `EN`. Connections include outer endpoints, [existing interior nodes](wire-geometry.md) and selected patch-center contacts. See the [wire-shape conventions](wire-shapes.md) for the expansion rules. The limit is 4,096 unknowns after expansion, counting two per patch.
* Supported ground modes are free space, perfect ground, simple reflection and [Sommerfeld ground](ground.md#default-wire-reactions) (`GN −1, 1, 0, 2`). The [mixed operator](mixed.md) retains NEC-2's separate patch image rules. On or inside a wire, [near-field samples](near-axis.md) follow the historical observation-radius convention. They do not resolve the conductor interior. Guarded cases include buried wires, ambiguous near-contacts, `EK` at patch contacts and `RP 1` following a change from finite to perfect ground.
* Voltage jobs cover `EX 0`, ordinary `LD 0–5`, compatible `EK`, `KH`, reciprocal `NT TL`, selected `CP` sequences and [`EX 5`](discontinuity.md) on a single free-space wire. The optional `EX` diagnostic with fourth integer 10 also accepts a single ordinary feed without a network. Supported print and observation controls include ordinary `PT PQ` selections, `XQ` cuts, `NE NH` and the listed `RP` modes. An impedance summary requires one wire feed and at most 40 frequencies. Normalized patterns require at most 1,200 points for fixed input or 20,000 for free input, without horizon clipping.
* [`EX 1–3`](incident-kernel.md) cover linearly and elliptically polarized incidence. Multiple incident angles share a structure factorization. Plain `XQ` with `PT 2` can report a single segment across at most 200 incidences at one frequency. The backend rejects zero counts for that table, a plane wave appended to an already solved open excitation group, and incident sweeps combined with networks or near fields.
* Saved systems support single-frequency `WG` and `GF` jobs with verified wire and patch continuations. `GF` needs a supplied or earlier saved structure and a calculation. A new `FR`, `GN` or `WG` in the same `GF` job and a discontinuity feed after `GF` are unsupported. The 1981 layout emulates the historical matrix partitions without writing scratch tapes. Timing fields measure this backend.

Invalid input raises `DeckError`. An unsupported combination raises its subclass `Unsupported`. Both carry line and card context where available. Numerical failure raises `ArithmeticError`. Invalid API arguments or imported bytes can raise `ValueError`. An iterator can yield earlier actions before a later numerical failure. The file adapter stages the entire output before publication. Exit codes are 0 for success, 3 for unsupported input, 2 for command usage and 1 for other handled failures. There is no fallback solver. Use trusted local decks. A dense matrix, one large field grid and the complete schedule still need to fit in memory.

## Implementation provenance

The package adapts the repository's earlier wire experiments, card interpreter and report writer. The 1981 listing and NEC2DX runs supply the historical numerical conventions, layouts and checks. The wheel includes the Python package, source for Antsolve's optional surface kernels and metadata. It excludes upstream solver binaries, solver source archives, the native research extension, the test corpus and user files. The [release checklist](release.md#before-publication) records outstanding provenance and distribution decisions.
