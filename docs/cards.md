# NEC-2 card coverage

Use the [free-field reader](cli.md#use-a-model-from-an-antenna-editor)
for NEC2DX decks and `--dialect fixed-bz` for January 1981 fixed columns.
The input dialect determines how to read each card. Use `--compat` to
select the historical calculation with either dialect.

## Reading the fields

The first two columns name the card. Geometry cards through `GE` take
two integers (I1–I2) followed by up to seven real numbers (F1–F7).
Control cards take four integers and up to six real numbers.
In [free fields](../examples/half.nec), omit trailing zeros or write
them explicitly. Keep interior zeros. In `FR 0 3 0 0 290 5`, the first
four numbers are integers and F1 is 290 MHz.

In [fixed columns](../examples/half-fixed.nec), use uppercase labels.
I1 takes three columns, each remaining integer five and each real ten.
Right-align numbers. Blanks after the first digit count as zeros.
Without a decimal point the reader assumes five decimal places for
geometry and three for controls. For example, a right-aligned `12`
in a voltage field means 0.012 V. Write `12.` for 12 V.

## Card index

See [program limits](backend.md#current-scope) for combinations and
[compatibility results](qualification.md) for historical comparisons.

| Card | Dialect | Behavior and limits |
| --- | --- | --- |
| `CM` | both | Comment record at the start of a job. |
| `CE` | both | End the comment block before geometry in every job, even with no `CM` cards. |
| `GW` | both | Straight wire, segment count, endpoints and radius. [Connections](wire-geometry.md) include existing interior segment nodes. |
| `GC` | both | [Taper](wire-geometry.md#arcs-tapers-and-helices) directly after a zero-radius `GW`. Both endpoint radii and the length ratio must be positive. |
| `GA` | both | [Arc or loop](wire-geometry.md#arcs-tapers-and-helices) made of straight chords. Historical readers ignore the fifth real field. |
| `SP` | both | [Patch declarations](surfaces.md), including shapes completed by `SC`. |
| `SM` | both | [Rectangular mesh](surfaces.md) subdivision in the original patch order. |
| `SC` | both | [Continuation](surfaces.md) of a patch, strip or mesh. The preceding declaration determines its meaning. |
| `GM` | both | [Move or repeat](wire-geometry.md) a selected suffix. Zero-tag behavior differs between profiles. |
| `GR` | both | [Rotational copies](wire-geometry.md), including selected repeated [patch contacts](surfaces.md). |
| `GX` | both | [Plane reflections](wire-geometry.md), including changes to the tag increment. |
| `GS` | both | [Scale preceding geometry](wire-geometry.md) outside an imported structure. Integer tags do not select a subset. |
| `GF` | both | [Read a saved structure](ngf.md). The saved matrix constrains frequency, medium, and permissible continuations. |
| `GE` | both | [Resolve connections](wire-geometry.md#connections-and-ek) before control cards. `GE 1` and electrical ground are independent. In free input only, set I2 to 1 or 2 for a [geometry dump](plots.md#unit-8). |
| `FR` | both | [Additive and multiplicative sweeps](#frequency-sweeps). A later card can replace a pending sweep. |
| `LD` | both | [Loading](#loads) types 0 through 5 on selected wires, with separate rules for saved segments. |
| `GN` | both | Free space, perfect ground, reflection approximation or [Sommerfeld ground](ground.md). A radial screen requires reflection ground. |
| `GD` | both | [Second medium and cliff](terrain.md) for subsequent patterns. Reuse the solution when the matrix is unchanged. |
| `KH` | both | Set F1 to a positive [interaction cutoff](solver-interface.md#how-the-default-solver-integrates-the-field) in wavelengths. Without `KH`, Antsolve uses full integration and NEC-2 uses one wavelength. |
| `EK` | both | [Extended wire kernel](wire-geometry.md#connections-and-ek) for NEC-2, [higher-order transverse correction](solver-interface.md#how-the-default-solver-integrates-the-field) for Antsolve. Only `EK -1` disables it. Unsupported at patch connections. |
| `EX` | both | [Voltage sources 0 and 5](excitation-fields.md) and [incident waves 1–3](incident-reports.md). Excitation 4 is unsupported. |
| `NT` | both | Reciprocal [two-port networks](networks.md) on wire terminals. |
| `TL` | both | [Transmission lines](networks.md), including inferred lengths. Singular line admittances are rejected. |
| `CP` | both | [Isolation](coupling.md) between wire ports through successive single-source calculations. |
| `PT` | both | Print wire currents for all segments (`-2`), none (`-1`) or a range (`0 tag first last`). Use `PT 2` for [receiving patterns](incident-reports.md). |
| `PQ` | both | Print wire charge using the same `-2`, `-1` and `0` options as `PT`. |
| `NE` | both | [Electric samples](numerics.md#near-fields-on-a-wire-or-its-extended-axis) on Cartesian or spherical grids. A sweep can defer the request. |
| `NH` | both | [Magnetic samples](numerics.md#near-fields-on-a-wire-or-its-extended-axis). A pending electric or magnetic request can be [replaced](#frequency-sweeps). |
| `RP` | both | Far fields, [cylindrical ground wave](ground.md#cylindrical-fields-for-rp-1), [terrain modes](terrain.md), [averages and normalization](normalized-reports.md). |
| `XQ` | both | Trigger a calculation. Use `XQ 1`, `XQ 2` or `XQ 3` to request a 0° azimuth cut, a 90° cut or both. A plain `XQ` immediately after `RP` does nothing. |
| `WG` | both | [Save a single-frequency system](ngf.md). It can be consumed by a later job or returned as file bytes. |
| `NX` | both | [New job](../ARCHITECTURE.md#state-and-invalidation) within the current program. Saved state and file connections can persist. |
| `EN` | both | End the program. Both `NX` and `EN` discard untriggered requests and echo their own fields without using them. |
| `GH` | free only | NEC2DX [helix and spiral](wire-geometry.md#arcs-tapers-and-helices). |
| `PL` | free only | NEC2DX [plot output](plots.md). Some valid requests produce empty files. |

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
The final frequency stays active when the sweep finishes. For additive
spacing the 1981 program repeatedly adds F2. NEC2DX computes F1 plus the
index times F2. Both apply a multiplier to the previous frequency.

At a single frequency, `NE` and `NH` run immediately. During a sweep
only one near-field request can wait for a trigger. For example, replace
the `RP` card of the [free-field dipole](../examples/half.nec) with
these cards, leaving `EN` in place.

```text
FR 0 3 0 0 290 5
NH 0 1 1 1 .1 0 0
NE 0 1 1 1 .1 0 0
RP 0 1 1 0 90 0
```

The second `FR` replaces the dipole's original frequency. `NE` replaces
`NH` and `RP` triggers the electric field and pattern at 290, 295 and
300 MHz. Omit `RP` and the job ends without solving any frequency.

## Loads

Use `LD type tag first last` followed by the real fields below. A nonzero
tag counts segments with that tag starting at one. Tag zero selects
absolute segment numbers. Use zero for both limits to load every
eligible segment. After a [restart](ngf.md#restart-behavior), only new
segments are eligible. Tagged counts start with the new wires and
absolute numbers still include the saved ones. To change a load on
a saved segment, rebuild the structure. F4–F6 appear only in the card echo.

| Type | Active real fields |
| --- | --- |
| 0–3 | F1 resistance, F2 inductance, F3 capacitance |
| 4 | F1 real impedance, F2 imaginary impedance |
| 5 | F1 wire conductivity in S/m |

For example, `LD 5 1 0 0 57471000. 1.` loads all segments tagged 1. The trailing `1.` appears in the card echo. It has no effect on the material or the impedance. All fields must still parse as finite numbers, and the backend requires positive conductivity.

At the start of a new load group, `LD -1` clears the previous loads and ignores all remaining fields. A following ordinary `LD` adds a new load. The backend still rejects `LD -1` inside an open group. In that position both historical programs skip the cancellation check and fall through to a series load.

See the [original field comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/load-fields.md) for the ignored inputs.

For physical component placement and units see [series loads](series-loads.md).
