# NEC-Neo antenna simulation backend

NEC-Neo runs a subset of NEC-2 wire, surface and mixed antenna programs on the CPU. It accepts free-field NEC2DX decks and fixed-column January 1981 decks, solves in double precision with PyTorch, returns unrounded numerical results and writes ordered NEC-2 reports. This is a development build. It has no user interface.

## Install and solve a dipole

Install from the repository with `python -m pip install .` in an environment with Python 3.10 or newer. The runtime uses PyTorch and NumPy. The Fortran reconstructions, PyNEC and the research packages are separate development tools.

```python
from necneo import simulate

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

Expect approximately **84.8163 + j48.0086 Ω** at segment 11 and **2.18 dBi** peak power gain. The frequency printed in the listing has fewer digits than the frequency used for the solve. Use `simulate(path.read_bytes(), dialect="fixed-bz")` to preserve fixed columns. A string argument is deck text, never a file name.

The file adapter also accepts a deck on standard input with `-` and writes to standard output by default. In a checkout, try

```sh
nec-neo benchmarks/models/half.nec -o half.out
python -m necneo --dialect fixed-bz benchmarks/fixed/half.nec -o half-fixed.out
```

Input dialects and output layouts are independent. Choose them explicitly when mixing profiles. A report can be rendered again with `run.render(layout="nec1981")` without repeating the numerical work.

| Input dialect | Interpretation | Default layout |
| --- | --- | --- |
| `free` | NEC2DX free fields, including collapsed comma/space separators and an optional `!` tail on numerical records | `nec2d` |
| `fixed-bz` | January 1981 I3 geometry tag, uppercase labels, blank-as-zero editing, implied decimal positions | `nec1981` |

## Program and results

`parse_program(data, dialect=...)` retains the source bytes, cards and line numbers and schedules ordered executions. `execute(program)` yields results. `simulate` collects them. A result identifies its job, trigger, frequency step and active excitation through `result.execution`. A frequency or angle sweep can produce several results under one card. Repeated observations can share one solution and a change in drive can reuse one factorization.

### Read unrounded quantities

| Access | Meaning |
| --- | --- |
| `result.frequency_mhz`, `result.impedances` | Frequency in MHz and complex input impedances in Ω, in source order |
| `result.solution.currents` and `.charge` | One complex center current in A and charge in C/m per segment, including rows omitted from the report |
| `result.solution.patch_currents` | One Cartesian complex surface current density in A/m per patch, shape `(m, 3)`. A wire-only case has shape `(0, 3)`. |
| `result.solution.ports` and `.terminals` | Source and network-connection phasors. Source current includes the external circuit. A terminal reports the conductor current. |
| `result.solution.accepted`, `.loss`, `.network_loss` and `.radiated` | Power in W. Incident waves have no voltage ports and return `None` for accepted and radiated power. |
| `result.solution.geometry` | Wire centers, lengths and radii divided by wavelength. `wavelength` is in metres. `result.execution.model` retains the physical wire and patch geometry. |
| `result.execution.incident` | Active plane wave, with polarization and angles in degrees. Voltage drives have `None`. |
| `result.observations` | Ordered field requests with `grid`, `points`, complex `values` and an optional `pattern` |
| `result.coupling`, `result.impedance_sweep`, `result.receiving` | [Coupling](coupling.md), impedance or receiving summary on the completing solve. Earlier results still carry their own currents. |
| `result.solution.asymmetry`, `.kcl_error` | Optional [admittance diagnostic](networks.md) and dimensionless current residual at floating network nodes |

Deck, segment and patch identifiers start at one. Python arrays start at zero. Results are read-only host data. Geometry derivatives use the lower-level [wire plan](gradients.md) with tensor inputs. Changing topology, segment count or a selected integration branch can invalidate a local derivative. The deck parser, report formatter and upper-level result arrays do not carry a PyTorch computation graph.

### Field requests

* `RP 0` returns (θ, φ) in degrees and complex (rEθ, rEφ) in V. The optional observation distance affects the printed field. `pattern` gives component gains, total gain, axial ratio, tilt and polarization sense. When requested it includes average power gain, solid angle, the normalization factor and normalized dB levels. [Normalized tables](normalized-reports.md) can use a different polarization component from the one printed alongside the angular grid.
* [`RP 1`](ground-wave-kernel.md) returns (ρ in m, φ in degrees, z in m) and complex (Eθ, Eφ, Er) in V/m at the observation point, including propagation phase. Height varies fastest. It has no gain pattern.
* Cartesian `NE` and `NH` return (x, y, z) in metres and the complex Cartesian field in V/m or A/m. X varies fastest. The input profile determines the historical [magnetic-field convention over Sommerfeld ground](ground.md#near-fields), even when the output layout is changed.

### Try ground and surface models

From the checkout the following examples run a horizontal dipole above lossy soil and two wires attached to a cylinder.

```python
from pathlib import Path
from necneo import simulate

ground, = simulate(Path("benchmarks/models/horizontal_g2.nec").read_bytes()).results
print(ground.impedances[0])  # about 49.7710 - j15.5037 ohms

drives = simulate(Path("compatibility/models/free/guide06.nec").read_bytes()).results
print(drives[0].solution.patch_currents.shape)  # (56, 3)
print(drives[1].coupling[0].db)  # about -13.709 dB
```

`GN 2` [generates a Sommerfeld table](somnec.md) for the first requested medium. To supply an existing native double-precision file, call `simulate(data, ground_table=read_grid(path))` after importing `read_grid` from `necneo`, or pass `--ground-table PATH` to the file adapter. The solver uses one table across all frequencies and `NX` jobs in a stream. It rejects a relative complex-permittivity mismatch of 0.001 or more. See [table lifetime](ground-lifetime.md) for narrow sweeps, negative conductivity and examples. Preflight checks the entire stream. A later table mismatch can therefore prevent publication of results a native solver would have printed before stopping.

## Current scope

These capabilities are conditional on options and combinations. The [development replay](phase2.md) lists measured coverage.

* The interpreter supports `CM CE`, uniform `GW`, `GS GE`, [surface declarations and patch transformations](surfaces.md), `FR`, `NX` and `EN`. Supported joins include exact outer wire endpoints and selected patch-center contacts. Geometry is limited to 4,096 unknowns, counting two per expanded patch. `GM GR GX` currently operate on patches before any wire is declared.
* Supported ground modes are free space, perfect ground, simple reflection and historical Sommerfeld/Norton (`GN −1, 1, 0, 2`). The [mixed operator](mixed.md) retains NEC-2's separate patch image rules. Wire near-field samples must be outside the conductor and off its axis. Guarded cases include buried wires, ambiguous near-contacts, `EK` at patch contacts and `RP 1` following a change from finite to perfect ground.
* Voltage jobs cover `EX 0`, ordinary `LD 0–5`, `EK` on compatible radii, `KH`, reciprocal `NT TL`, selected `CP` sequences and the [`EX 5` discontinuity source](discontinuity.md) on a single free-space wire. They support ordinary `PT PQ` selections, `XQ`, both field grids and the listed `RP` modes. A normalized impedance sweep requires one wire feed and at most 40 frequencies. A normalized gain grid requires at most 1,200 points without horizon clipping.
* [`EX 1–3`](incident-kernel.md) cover linearly and elliptically polarized incidence. Multiple incident angles share a structure factorization. Plain `XQ` with `PT 2` can report a single segment across at most 200 incidences at one frequency. The backend rejects zero counts for that table, a plane wave appended to an already solved open excitation group, and incident sweeps combined with networks or near fields.
* Wire transformations, taper, interior wire contacts, numerical Green’s function files (`WG GF`), plot files (`PL`) and several specialized controls remain unsupported. The fixed layout projects the historical matrix partition count when applicable and labels emulation in the banner. The solve stays in memory and creates no native scratch files. Timing fields measure the current backend.

Invalid input raises `DeckError`. Unsupported combinations raise its subclass `Unsupported`. Both include the line and card when available. Numerical failure raises `ArithmeticError`. The command returns 0 on success, 3 for unsupported input, 2 for usage errors and 1 for other handled failures. It finishes rendering before writing and refuses an existing output file. There is no fallback solver. Use trusted local decks. Large frequency sweeps, dense matrices and long listings can require substantial memory.

## Implementation provenance

The package adapts the repository's earlier wire experiments, card interpreter and report writer. The 1981 listing and NEC2DX runs supply the historical numerical conventions, layouts and checks. The wheel contains the Python package and metadata. It excludes upstream solver binaries, solver source archives, the optional native research extension, the test corpus and user files. The project makes no release or redistribution claim. Review the source and provenance notes before distributing a release.
