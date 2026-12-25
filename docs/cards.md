# NEC-2 card coverage

Use this table to look up a card, what Antsolve accepts and which
[deck reader](cli.md) recognizes it. The January 1981 reader uses fixed
columns. NEC2DX also reads `GH` and `PL` in free-field decks.

Counts come from the [December 2026 compatibility inventory](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/inventory/scorecard.tsv).
They count each passing program once per card and reader, over 141 fixed
and 147 free-field programs. Twelve guarded pairs are excluded. A dash
means the reader lacks the card. Zero means a separate test supplied
the coverage. A passing example establishes only the options exercised.

| Card | Fixed | Free | Behavior and limits |
| --- | ---: | ---: | --- |
| `CM` | 92 | 88 | [Comment record](../antsolve/cards.py). Preserve the source text. Use uppercase labels for fixed input. |
| `CE` | 141 | 147 | End the comment block before geometry, including after a [job change](../tests/test_guide_controls.py). |
| `GW` | 137 | 143 | Straight wire, segment count, endpoints and radius. [Connections](wire-geometry.md) include existing interior segment nodes. |
| `GC` | 0 | 0 | [Taper](wire-geometry.md#arcs-tapers-and-helices) directly after a zero-radius `GW`. Both endpoint radii and the length ratio must be positive. |
| `GA` | 0 | 0 | [Arc or loop](wire-geometry.md#arcs-tapers-and-helices) made of straight chords. Historical readers ignore the fifth real field. |
| `SP` | 7 | 7 | [Patch declarations](surfaces.md), including shapes completed by `SC`. |
| `SM` | 7 | 7 | [Rectangular mesh](surfaces.md) subdivision in the original patch order. |
| `SC` | 10 | 10 | [Continuation](surfaces.md) of a patch, strip or mesh. The preceding declaration determines its meaning. |
| `GM` | 1 | 1 | [Move or repeat](wire-geometry.md) a selected suffix. Zero-tag behavior differs between profiles. |
| `GR` | 2 | 2 | [Rotational copies](wire-geometry.md), including selected repeated [patch contacts](surfaces.md). |
| `GX` | 2 | 2 | [Plane reflections](wire-geometry.md), including changes to the tag increment. |
| `GS` | 3 | 4 | [Scale preceding geometry](wire-geometry.md) outside an imported structure. Integer tags do not select a subset. |
| `GF` | 1 | 1 | [Read a saved structure](ngf.md). The saved matrix constrains frequency, medium, and permissible continuations. |
| `GE` | 141 | 147 | [Resolve connections](wire-geometry.md) before control cards. `GE 1` and electrical ground are independent. |
| `FR` | 130 | 136 | [Additive and multiplicative sweeps](#frequency-sweeps). A later card can replace a pending sweep. |
| `LD` | 7 | 12 | [Loading](#loads) types 0 through 5 on selected wires, with separate rules for saved segments. |
| `GN` | 41 | 40 | Free space, perfect ground, reflection approximation or [Sommerfeld ground](ground.md). A radial screen requires reflection ground. |
| `GD` | 0 | 0 | [Second medium and cliff](terrain.md) for subsequent patterns. Reuse the solution when the matrix is unchanged. |
| `KH` | 1 | 1 | [Interaction cutoff](solver-interface.md#how-the-default-solver-integrates-the-field) carried through solve and restart. If omitted, Antsolve uses full integration and NEC-2 uses one wavelength. |
| `EK` | 14 | 15 | [Extended wire kernel](wire-geometry.md#connections-and-ek) for NEC-2, [higher-order transverse correction](solver-interface.md#how-the-default-solver-integrates-the-field) for Antsolve. Only `EK -1` disables it. Guarded at patch connections. |
| `EX` | 141 | 147 | [Voltage sources 0 and 5](excitation-fields.md) and [incident waves 1–3](incident-reports.md). Excitation 4 is unsupported. |
| `NT` | 2 | 2 | Reciprocal [two-port networks](networks.md) on wire terminals. |
| `TL` | 6 | 6 | [Transmission lines](networks.md), including inferred lengths. Singular line admittances are rejected. |
| `CP` | 1 | 1 | [Isolation](coupling.md) between wire ports through successive single-source calculations. |
| `PT` | 4 | 9 | [Current selection](../antsolve/requests.py) and limited [receiving patterns](incident-reports.md). |
| `PQ` | 3 | 3 | [Charge selection](../antsolve/requests.py) using a segment range or suppression. |
| `NE` | 8 | 8 | [Electric samples](numerics.md#near-fields-on-a-wire-or-its-extended-axis) on Cartesian or spherical grids. A sweep can defer the request. |
| `NH` | 3 | 3 | [Magnetic samples](numerics.md#near-fields-on-a-wire-or-its-extended-axis). A pending electric or magnetic request can be [replaced](../tests/test_observation_order.py). |
| `RP` | 133 | 139 | Far fields, [ground wave](ground-wave-kernel.md), [terrain modes](terrain.md), [averages and normalization](normalized-reports.md). |
| `XQ` | 37 | 37 | [Execution trigger](../tests/test_backend_sequences.py) with optional pattern cuts. Observe historical handling of an earlier trigger. |
| `WG` | 1 | 1 | [Save a single-frequency system](ngf.md). It can be consumed by a later job or returned as file bytes. |
| `NX` | 4 | 4 | [New job](../ARCHITECTURE.md#state-and-invalidation) within the current program. Saved state and file connections can persist. |
| `EN` | 141 | 147 | End the program. [Discard deferred requests](../tests/test_observation_order.py) without an execution trigger. `NX` and `EN` [echo all fields](../tests/test_report_options.py) and branch on the mnemonic alone. |
| `GH` | — | 0 | NEC2DX [helix and spiral](wire-geometry.md#arcs-tapers-and-helices). |
| `PL` | — | 4 | NEC2DX [plot output](plots.md). Some valid requests produce empty files. |

## What covers the zeros

The [shape controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/wire-shapes.tsv) add `GA` and `GC`
for both readers and `GH` for NEC2DX. [Terrain controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/evidence/phase3/native/wire-controls.txt)
exercise `GD`. All 33 mnemonics in the historical fixed-column grammar
have a passing comparison. The [local test](../tests/test_card_scope.py)
checks the list of mnemonics and their dialects. See [program limits](backend.md#current-scope)
and [how compatibility was scored](qualification.md).

## Frequency sweeps

On `FR`, set I1 to 0 for additive steps or 1 for multiplication.
I2 gives the count (zero means one). F1 is the first frequency in MHz.
F2 is the step in MHz or the multiplier.
**F3 does not set a stop frequency.** The remaining fields must parse
as numbers, even when only echoed.

| FR card | Frequencies printed in the report, MHz |
| --- | --- |
| `FR 0 3 0 0 220 10 240` | 220, 230, 240 |
| `FR 0 3 0 0 220 10 360` | 220, 230, 240 |
| `FR 0 3 0 0 220 0 360` | 220, 220, 220 |
| `FR 1 3 0 0 200 1.1 355` | 200, 220, 242 |

Put `FR` before the first action that should use the new frequency.
The default solver warns about a trailing, unused `FR`. In compatibility
mode check the frequency printed in the listing. Without an earlier
`FR`, an ordinary deck starts at
[299.8 MHz](https://www.nec2.org/part_3/cards/fr.html).

A later `FR` replaces an unused request. `EN` and `NX` discard one.
During a sweep, `NE` and `NH` wait for an execution trigger such as `RP`.
The final frequency stays active when the sweep finishes. For additive
spacing the 1981 program repeatedly adds F2. NEC2DX computes F1 plus the
index times F2. Both apply a multiplier to the previous frequency.

## Loads

The `LD` type determines which fields affect the load. F4–F6 appear only
in the card echo.

| Type | Active real fields |
| --- | --- |
| 0–3 | F1 resistance, F2 inductance, F3 capacitance |
| 4 | F1 real impedance, F2 imaginary impedance |
| 5 | F1 wire conductivity in S/m |

For example, `LD 5 1 0 0 57471000. 1.` loads all segments tagged 1. The trailing `1.` appears in the card echo. It has no effect on the material or the impedance. All fields must still parse as finite numbers, and the backend requires positive conductivity.

At the start of a new load group, `LD -1` clears the previous loads and ignores all remaining fields. A following ordinary `LD` adds a new load. The backend still rejects `LD -1` inside an open group. In that position both historical programs skip the cancellation check and fall through to a series load.

See the [original field comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/load-fields.md) for the ignored inputs.

For physical component placement and units see [series loads](series-loads.md).

```sh
python -m unittest tests.test_card_scope tests.test_frequency_cards tests.test_load_fields
```
