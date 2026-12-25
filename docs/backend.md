# Running NEC-2 programs from Python

Pass a deck to `simulate` for an ordered run, or parse it once and
stream the actions with `execute`. Both use the [default solver](solver-interface.md).
Import the same functions from `antsolve.compat` for a historical
calculation. For live dimensions and geometry derivatives, start with
[Python wire designs](design.md).

## Solve a dipole

After [installation](../README.md#install-and-run-the-optimizer), run
these examples from the top of the checkout or unpacked source archive.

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

Expect approximately **85.0002 + j49.3462 Ω** at segment 11 and
**2.18 dBi** peak power gain. The listing rounds the frequency.
Read the full value from `result.frequency_mhz`.

Pass a string for deck text or read a file with `path.read_bytes()`.
Use `simulate(path.read_bytes(), dialect="fixed-bz")` for a
[fixed-column deck](../examples/half-fixed.nec). The same
[input rules](cli.md#use-a-model-from-an-antenna-editor) apply in Python
and on the command line. `run.render(layout="nec1981")` changes the
report format without rerunning the numerical calculation.

| Input dialect | Interpretation | Default layout |
| --- | --- | --- |
| `free` | NEC2DX free fields, including collapsed comma/space separators and an optional `!` tail on numerical records | `nec2d` |
| `fixed-bz` | January 1981 I3 geometry tag, uppercase labels, blank-as-zero editing, implied decimal positions | `nec1981` |

## Program and results

`parse_program(data, dialect=…, green=…)` retains source bytes, card line
numbers and an ordered schedule. `program.structures[job - 1]` records
the geometry at `GE`, even in a job without calculations. Each scheduled
action produces a `Result` or a `GreenResult`. A single trigger can
request many frequencies or incidences.

`simulate` collects these records in `run.actions`. Select ordinary
solutions with `run.results` and saves with `run.saves`.
`result.execution` identifies the job, trigger, frequency step and
excitation. Check `run.listing` and `run.artifacts` before marking a job
complete. Rendering is lazy. A six-digit tag can fit the input and
overflow a report column after solving.

For a large sweep, iterate over `execute(program)` to handle each
result as it arrives. The [quarter-wave vertical](../examples/vertical.nec)
has one job, three frequencies and no saves.

```python
from pathlib import Path
from antsolve import execute, parse_program

program = parse_program(Path("examples/vertical.nec").read_bytes())
for action in execute(program):
    print(action.frequency_mhz, action.impedances[0])
```

`parse_program` and `simulate` accept `max_actions=` to limit the entire
deck, including repeated requests and `NX` jobs. The default is 1,000,000.
Pass a positive integer to change it, or `None` to lift the aggregate
limit. The parser still limits a single frequency and incidence sweep
to 100,000 actions. It checks each group before expanding it. Field
samples within an observation do not count as separate actions.

### Read unrounded quantities

Wire segment numbers start at one. Python arrays start at zero.
Results are read-only host data, detached from PyTorch.

| Access | Meaning |
| --- | --- |
| `result.frequency_mhz`, `result.impedances` | Frequency in MHz and complex input impedances in Ω, in source order |
| `result.solution.currents` and `.charge` | One complex center current in A and charge in C/m per segment, including rows omitted from the report |
| `result.solution.patch_currents` | One Cartesian complex surface current density in A/m per patch, shape `(m, 3)`. A wire-only case has shape `(0, 3)`. |
| `result.solution.ports` and `.terminals` | Source and network-connection phasors. Source current includes the external circuit. A terminal reports the conductor current. |
| `result.solution.accepted`, `.loss`, `.network_loss` and `.radiated` | Signed power in W. Incident waves have no voltage ports and return `None` for accepted and radiated power. |
| `result.solution.network_pivots` | Ordered pairs of elimination step and squared pivot magnitude for small [network pivots](networks.md#small-network-pivots) |
| `result.solution.geometry` | Wire centers, lengths and radii divided by wavelength. `wavelength` is in metres. `result.execution.model` retains the physical wire and patch geometry. |
| `result.execution.incident` | Active [plane wave](incident-reports.md), with polarization and angles in degrees. Voltage drives have `None`. |
| `result.observations` | Ordered field requests with `grid`, `points`, complex `values` and an optional `pattern` |
| `result.coupling`, `result.impedance_sweep`, `result.receiving` | [Coupling](coupling.md), [impedance](excitation-fields.md#when-does-the-impedance-summary-appear) or [receiving](incident-reports.md#receiving-summaries) summary on the completing solve. Earlier results still carry their own currents. |
| `result.solution.asymmetry`, `.kcl_error` | Optional [admittance diagnostic](networks.md#driving-point-admittance-asymmetry) and dimensionless current residual at floating network nodes |

The [signed power budget](normalized-reports.md#signed-power) can
give 100% efficiency even when input power is negative. To check
energy independently, [integrate the pattern](diagnostics.md#integrate-a-deck-pattern).

### Field requests

* `RP 0` samples θ from +z and φ from +x toward +y, both in degrees.
  `points` lists (θ, φ) with θ varying fastest. `values` gives complex
  rEθ and rEφ in volts. Range affects the printed field. `pattern`
  includes gains, polarization and any requested
  [averages or normalization](normalized-reports.md).
* [`RP 1`](ground.md#cylindrical-fields-for-rp-1) gives (ρ, φ, height)
  in metres, degrees and metres, with height varying fastest. The
  propagated Eθ, Eφ and Er are in V/m. `pattern` is `None`.
* [`RP 2–6`](terrain.md) use the angular conventions of `RP 0` with a
  ground boundary or screen. Average-only reports retain the samples in Python.
* `NE` and `NH` return Cartesian positions in metres and complex Cartesian
  fields in V/m or A/m. Mode 0 varies X fastest. Mode 1 takes radius in
  metres followed by φ and θ in degrees, varying radius first. Empty
  grids have three columns. Check the [on-wire radius](numerics.md#near-fields-on-a-wire-or-its-extended-axis)
  and [magnetic field convention over soil](ground.md#near-fields).

### Use a wire calculation in PyTorch

`antsolve.compat.wire_plan` selects a historical voltage-driven wire
calculation, preserving `EK`, `KH`, loads and ground. For multiple actions,
supply the zero-based `index` in `program.executions`. The earlier name
`antsolve.wire_plan` is deprecated.

```python
from pathlib import Path
from antsolve import parse_program
from antsolve.compat import wire_plan

dipole = parse_program(Path("examples/half.nec").read_bytes())
plan = wire_plan(dipole)
g = plan.geometry()
matrix, rhs, coefficients, (a, b, c) = plan.solve(g)
feed = plan.feeds[0]
print((plan.voltage[feed] / (a + c)[feed]).item())
```

The center current in amperes is `a + c`. Retain all three arrays for
`plan.field(g, (a, b, c), theta, phi)` and project them on the geometry
`g` that produced them. `voltage=` and `loads=` replace complete segment
vectors in volts and ohms. See [units and batch shapes](numerics.md)
and [a derivative at two frequencies](numerics.md#differentiate-a-dipole-at-two-frequencies).
Use `execute` for networks, saved systems, mixed surfaces, incident waves
or a discontinuity drive.

### Try ground and surface models

A vertical dipole excites a 10 cm metal cube over soil. Each
[`SP` card](surfaces.md) describes one face by its center, outward
normal angles and area. The first face points toward the dipole.

```python
from antsolve import simulate

result, = simulate("""CE Vertical dipole and a metal cube over soil
SP 0 0  .05 0 .5 0 0 .01
SP 0 0 -.05 0 .5 0 180 .01
SP 0 0 0  .05 .5 0 90 .01
SP 0 0 0 -.05 .5 0 270 .01
SP 0 0 0 0 .55 90 0 .01
SP 0 0 0 0 .45 -90 0 .01
GW 1 21 .2 0 .25 .2 0 .75 .001
GE 1
GN 2 0 0 0 13 .005
FR 0 1 0 0 299.8
EX 0 1 11 0 1
XQ
EN
""").results
print(result.impedances[0])
print(result.solution.patch_currents[0, 2])  # z component on the first face
```

On this coarse mesh expect **76.54 + j46.87 Ω** at the feed and
**−15.72 + j10.39 mA/m** on the face. Refine the faces before relying
on the current. `GN 2` uses a [Sommerfeld table](somnec.md) for the
wire interaction. Patch terms use the reflection approximation.
To supply a table, import `read_grid` from `antsolve` and pass
`ground_table=read_grid(path)`. Check the [reuse tolerance](somnec.md#table-lifetime)
across frequencies and jobs.

### Saved systems and external outputs

`run.artifacts` maps file names to bytes in memory, including requested
empty files. A [`WG` save](ngf.md) uses `fort.20` for fixed input or
`NGF2D.NEC` for free input. A later `GF` can read that file across `NX`
or in a separate call. Here compatibility mode saves the dipole without
a source, then drives its center segment.

```python
from antsolve.compat import read_green, simulate

writer = simulate("""CE Save the dipole
GW 1 21 0 0 -.25 0 0 .25 .001
GE
FR 0 1 0 0 299.792458
WG
EN
""")
saved = read_green(writer.artifacts["NGF2D.NEC"])
reader = """CE Feed the dipole
GF
GE
EX 0 1 11 0 1
XQ
EN
"""
result, = simulate(reader, green=saved).results
print(result.added_unknowns, result.impedances[0])  # 0, about 84.816 + j48.009 ohms
```

Repeat `GE 1` on a grounded continuation to keep the image connection.
Check [solver and subdivision restrictions](solver-interface.md#saved-calculations).
The [array example](../examples/restart_array.py) saves to disk and
changes the phase of a second drive with each solver.

In the free reader [`PL`](plots.md) opens `PLTDAT.NEC`. A geometry
dump before `PL` uses `fort.8`.

### Process workers

A worker process can return a `Run` or individual results. The records
preserve read-only arrays, shared solutions and any already rendered
outputs. Bare arrays follow NumPy's serialization rules. Use matching
Python environments. Keep the inputs, reports and explicit artifact
bytes for long-term storage.

## Current scope

Consult the [card index](cards.md) for supported options. These limits
often matter when bringing in an existing model.

* Expanded deck geometry permits 4,096 unknowns, counting two per
  [patch](surfaces.md). Buried wires, ambiguous contacts and `EK` at a
  patch contact are unsupported. For sheets, tubes and dielectric objects
  see [surface models in Python](assemblies.md).
* For [voltage sources](excitation-fields.md), an impedance summary
  requires one wire feed, no patches, networks or coupling, and at most
  40 frequencies. [Plane-wave receiving summaries](incident-reports.md)
  allow at most 200 directions at one frequency.
* Normalized patterns allow 1,200 points for fixed input and 20,000
  for free input, without horizon clipping. `RP 1` after a switch from
  finite to perfect ground is unsupported.
* `WG` and `GF` work at one frequency. A continuation needs a calculation.
  Leave out new `FR`, `GN` and `WG` cards and `EX 5` in the `GF` job.

Invalid input raises `DeckError`. Unsupported combinations raise its
subclass `Unsupported`. Both retain card context where available.
Bad API arguments and imported bytes can raise `ValueError`. A stream
can yield earlier actions before a numerical `ArithmeticError`.
See [architecture](../ARCHITECTURE.md) for reuse and failure handling.
