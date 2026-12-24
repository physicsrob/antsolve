# NEC-2 card coverage

**All 33 mnemonics in the [January 1981 grammar](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/contracts/README.md) occur in a passing fixed-column comparison.** The free-field suite also exercises `GH` and `PL`. A card can have many options. Seeing it in a successful deck demonstrates that particular use and sequence. It cannot establish support for every combination.

The two count columns show how many passing programs contain the card in the [development inventory](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/inventory/scorecard.tsv). Count repeated cards once per program and reader. Comments can differ between serializations. The columns contain 141 fixed and 147 free programs and omit twelve guarded pairs. A dash denotes a mnemonic absent from the January 1981 reader.

| Card | Fixed | Free | Behavior and limits |
| --- | ---: | ---: | --- |
| `CM` | 92 | 88 | [Comment record](../antsolve/cards.py). Preserve the source text. Use uppercase labels for fixed input. |
| `CE` | 141 | 147 | End the comment block before geometry, including after a [job change](../tests/test_guide_controls.py). |
| `GW` | 137 | 143 | Straight wire, segment count, endpoints and radius. [Connections](wire-geometry.md) include existing interior segment nodes. |
| `GC` | 0 | 0 | [Taper](wire-shapes.md) directly after a zero-radius `GW`. Both endpoint radii and the length ratio must be positive. |
| `GA` | 0 | 0 | [Arc or loop](wire-shapes.md) made of straight chords. Historical readers ignore the fifth real field. |
| `SP` | 7 | 7 | [Patch declarations](surfaces.md), including shapes completed by `SC`. |
| `SM` | 7 | 7 | [Rectangular mesh](surfaces.md) subdivision in the original patch order. |
| `SC` | 10 | 10 | [Continuation](surfaces.md) of a patch, strip or mesh. The preceding declaration determines its meaning. |
| `GM` | 1 | 1 | [Move or repeat](wire-geometry.md) a selected suffix. Zero-tag behavior differs between profiles. |
| `GR` | 2 | 2 | [Rotational copies](wire-geometry.md), including selected repeated [patch contacts](surfaces.md). |
| `GX` | 2 | 2 | [Plane reflections](wire-geometry.md), including changes to the tag increment. |
| `GS` | 3 | 4 | [Scale preceding geometry](wire-geometry.md) outside an imported structure. Integer tags do not select a subset. |
| `GF` | 1 | 1 | [Read a saved structure](ngf.md). The saved matrix constrains frequency, medium, and permissible continuations. |
| `GE` | 141 | 147 | [Resolve connections](wire-geometry.md) before control cards. `GE 1` and electrical ground are independent. |
| `FR` | 130 | 136 | [Additive and multiplicative sweeps](frequency-cards.md). A later card can replace a pending sweep. |
| `LD` | 7 | 12 | [Loading](load-fields.md) types 0 through 5 on selected wires, with separate rules for saved segments. |
| `GN` | 41 | 40 | Free space, perfect ground, reflection approximation or [Sommerfeld ground](ground.md). A radial screen requires reflection ground. |
| `GD` | 0 | 0 | [Second medium and cliff](terrain.md) for subsequent patterns. Reuse the solution when the matrix is unchanged. |
| `KH` | 1 | 1 | [Interaction cutoff](solver-interface.md#what-is-shared) carried through solve and restart. If omitted, Antsolve uses full integration and NEC-2 uses one wavelength. |
| `EK` | 14 | 15 | [Extended wire kernel](wire-geometry.md#connections-and-ek) for NEC-2, [higher-order transverse correction](solver-interface.md#what-is-shared) for Antsolve. Only `EK -1` disables it. Guarded at patch connections. |
| `EX` | 141 | 147 | [Voltage sources](excitation-fields.md), [incident waves 1–3](incident-kernel.md) and limited [discontinuity feed 5](discontinuity.md). See [single-frequency summaries](single-frequency-ex.md). Excitation 4 is outside the implementation. |
| `NT` | 2 | 2 | Reciprocal [two-port networks](networks.md) on wire terminals. |
| `TL` | 6 | 6 | [Transmission lines](networks.md), including inferred lengths. Singular line admittances are rejected. |
| `CP` | 1 | 1 | [Isolation](coupling.md) between wire ports through successive single-source calculations. |
| `PT` | 4 | 9 | [Current selection](../antsolve/requests.py) and limited [receiving patterns](incident-reports.md). |
| `PQ` | 3 | 3 | [Charge selection](../antsolve/requests.py) using a segment range or suppression. |
| `NE` | 8 | 8 | [Electric samples](near-axis.md) on Cartesian or spherical grids. A sweep can defer the request. |
| `NH` | 3 | 3 | [Magnetic samples](near-axis.md). A pending electric or magnetic request can be [replaced](../tests/test_observation_order.py). |
| `RP` | 133 | 139 | Far fields, [ground wave](ground-wave-kernel.md), [terrain modes](terrain.md), [averages and normalization](normalized-reports.md). |
| `XQ` | 37 | 37 | [Execution trigger](../tests/test_backend_sequences.py) with optional pattern cuts. Observe historical handling of an earlier trigger. |
| `WG` | 1 | 1 | [Save a single-frequency system](ngf.md). It can be consumed by a later job or returned as file bytes. |
| `NX` | 4 | 4 | [New job](../ARCHITECTURE.md#state-and-invalidation) within the current program. Saved state and file connections can persist. |
| `EN` | 141 | 147 | End the program. [Discard deferred requests](../tests/test_observation_order.py) without an execution trigger. `NX` and `EN` [echo all fields](../tests/test_report_options.py) and branch on the mnemonic alone. |
| `GH` | — | 0 | NEC2DX [helix and spiral](wire-shapes.md). |
| `PL` | — | 4 | NEC2DX [plot output](plots.md). Some valid requests produce empty files. |

## What covers the zeros

The [shape controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/wire-shapes.tsv) add 11 programs with `GA` and eight with `GC` per reader, plus nine with `GH` for NEC2DX. Some contain multiple kinds of wire. The [geometry and terrain controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/wire-controls.txt) add 11 with `GD` per reader. The [offline check](../tests/test_card_scope.py) matches counted inputs by digest, checks the source list against the parser and verifies the table above. These controls do not increase the [independent sample](qualification.md).

For detailed restrictions see the [backend guide](backend.md#current-scope). The [earlier requirements study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/contracts/README.md) records individual historical options and the status of the original prototype. Its parser counts describe that earlier implementation.
