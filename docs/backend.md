# NEC-Neo wire antenna backend

NEC-Neo runs a subset of NEC-2 wire antenna programs on the CPU. It accepts free-field NEC2DX decks and fixed-column January 1981 decks, solves in double precision with PyTorch, returns unrounded numerical results and writes ordered NEC-2 reports. This is a development build. It has no user interface.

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

- `parse_program(data, dialect=...)` resolves the full input and retains its source bytes, raw cards, line numbers and scheduled executions. `execute(program)` yields results in request order. `simulate` collects them and formats `run.listing` only on first access.
- Each `Result` identifies its job, trigger and step through `execution`. A frequency sweep emits a result per step. Additional observations can share a previous `solution`. Use `result.impedances` for complex ohms in source order.
- `solution.currents` and `solution.charge` are complex arrays in A and C/m for every segment, including rows omitted by print controls. Arrays are indexed from zero. Deck and port numbers start at one. Geometry is normalized to `solution.geometry.wavelength` in metres.
- `solution.ports` contains source phasors. `solution.terminals` contains wire phasors at network connection points. Their currents can differ at the same segment. `accepted`, `loss`, `network_loss` and `radiated` are watts. `kcl_error` is the dimensionless floating-terminal current residual.
- `observation.grid.kind` selects RP, NE or NH. RP rows contain θ and φ in degrees in `points`, complex far-field rE components in volts in `values`, and gain and polarization in `pattern`. Finite range applies to the printed field only. Near-field rows give XYZ in metres and complex E in V/m or H in A/m. The first coordinate varies fastest.
- `run.results` contains read-only host arrays for analysis and printing. For geometry derivatives, use the lower-level `necneo.kernels.Plan` with tensor endpoints. Changing the topology, segment count or a historical branch can invalidate a local gradient.

## Current scope

The interpreter supports CM/CE, uniform GW wires, GS, GE, FR sweeps, voltage sources (EX 0), free space, perfect ground and simple reflection (GN −1, 1 and 0), ordinary LD 0–5 loads, EK on equal radii, KH, reciprocal NT and TL, PT/PQ selections, XQ, ordinary RP power patterns, Cartesian NE/NH, NX and EN. Support depends on the options and combinations. The wire kernel requires exact outer endpoint joins. Near fields are limited to exterior, off-axis points on ordinary free-space models. A multiwire junction, sweep, shared solution or network is still one program.

Sommerfeld ground (GN 2), surface patches, unverified near-contacts, incident waves, specialized excitations, normalized or directive RP tables, saved matrices and plot files remain outside this subset. The fixed layout projects the historical matrix block counts for 64–300 segments and labels the emulation in the banner. The CPU timing fields measure the current backend. It creates no Fortran scratch files.

Invalid input raises `DeckError` and unsupported combinations raise its subclass `Unsupported`. Both include the line and card when available. Numerical failure raises `ArithmeticError`. The command returns 0 on success, 3 for unsupported input, 2 for usage errors and 1 for other handled failures. It finishes rendering before writing and refuses an existing output file. There is no solver fallback. The collected interface is intended for trusted local decks. Large frequency sweeps, dense matrices and long listings can require substantial memory.

## Implementation provenance

The package adapts the repository's earlier wire experiments, card interpreter and report writer. The 1981 listing and NEC2DX runs supply the historical numerical conventions, layouts and checks. The wheel contains the Python package and metadata. It excludes upstream solver binaries, solver source archives, the optional native research extension, the test corpus and user files. The project makes no release or redistribution claim. Review the source and provenance notes before distributing a release.
