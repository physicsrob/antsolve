# Wire geometry compatibility

Use the interpreted model from `parse_program` when segment order, junctions and legacy ground flags matter. A direct low-level `Plan` takes already resolved spans. It assumes fixed topology during subsequent numerical evaluations.

## Expansion and selection

[The transforms](../antsolve/transforms.py) follow the order of the input cards. `GR` forms each generation from the preceding generation using the listing's rounded full turn. `GX` reflects through the z, y and x planes in that order. Its tag increment doubles after each selected plane. Both preserve untagged wires.

`GM` rotates about x, y and z and then translates. The starting tag selects a suffix of the segment stream. Zero copies move that suffix in place. A positive count appends successive generations. The [GM zero-tag control](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/changes/gm-zero.nec) illustrates a consequential dialect difference. The January 1981 build increments a zero tag during a move and selects segment 11 for the feed. NEC2DX preserves a zero tag and selects segment 18. They produce 110.789 + j46.7252 Ω and 43.2299 − j149.792 Ω respectively.

`GS` uses the first real value to scale preceding positions and wire radii. Patch areas change by the square of the factor. Both readers ignore the two integers and the remaining reals. For example, `GS 2 2 0.75` also scales a wire tagged 1. All transforms respect the boundary between saved `GF` wires and the new geometry. The historical cell size is retained separately from the full ordered model. Additional geometry can cancel active symmetry while keeping previously generated segments.

Both historical programs step `WIRE` cumulatively and substitute the supplied final endpoint **before** applying any transforms. Each transform acts on every segment boundary. A transformed or split wire retains its interior vertices for connection tests and segment listings. The numerical plan continues to take one pair of endpoints for each uniform span. Constructing a `Wire` directly or using `dataclasses.replace` on it starts a fresh span.

## Connections and EK

A job starts with the ordinary kernel. An `EK` card enables the extended kernel unless the first integer is −1. This includes blank `EK`, `EK 0` and `EK 1`. The other fields stay in the echo. Both historical programs set `IEXK` at label 320 and clear it only for −1. A switch rebuilds the matrix without necessarily printing a new frequency banner.

The [seven switches and restarts](../tests/test_kernel_control.py) compare a centre-fed 0.5 m dipole with 11 segments and a 3 mm radius under both native readers. At 299.8 MHz its impedance is 89.2214 + j49.5933 Ω with the ordinary kernel and 89.0987 + j49.3074 Ω with the extended kernel. Switching back recovers the original value.

[Connection resolution](../antsolve/topology.py) occurs at `GE`, before any load or source selection. A tap into an existing interior node splits the wire representation at that node and retains every original segment number. Crossing between nodes leaves the wires separate.

For each incident segment, the distance test sums absolute coordinate differences and compares them with 0.001 times that segment's length. A well-defined junction must satisfy each incident end's test. `CONECT` adds the ends in segment order, counting a through-wire twice, then divides by the number of ends. The order matters for a vertical segment whose printed azimuth depends on a tiny horizontal displacement. Geometry with one-way or non-transitive contacts is rejected. A junction can contain at most 30 incident ends.

`GE 1` takes precedence at the plane. One end within the historical tolerance snaps to z = 0 and connects to its own image. A wire below the allowed tolerance or a segment in the plane is rejected. `GE` controls these connections independently of `GN`, which selects the electrical environment.

When `EK` is active, [the wire kernel](../antsolve/kernels/wire.py) chooses the approximation separately at each end. A bend, multiple junction or radius change beyond the listing's tolerance uses the ordinary endpoint treatment. For geometry optimization, keep shared endpoints tied together and rebuild the plan if topology or an EK decision changes.

## Repeated segments

The public xnec2c `airplane.nec` file contains the same segment twice, in opposite directions. At 10 MHz a diagnostic run of [instrumented NEC2DX](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/intermediates/capture.py) agreed on the local fields of all 73,984 segment pairs to within 4.6 × 10⁻⁹ in absolute value. Six basis coefficients in segment columns 117 and 118 accounted for the matrix discrepancy.

[The kernel](../antsolve/kernels/wire.py) now distinguishes `TRIO` calling `SBF` for matrix assembly from `TBF` for current reconstruction. If both ends share the same neighbour, `SBF` returns the last matching contribution on both visits. `TBF` retains both contributions separately. The relative matrix error fell from 1.49 × 10⁻³ to 7.34 × 10⁻¹⁴ at 10 MHz. All 11 frequencies passed in both readers. Two [small controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_wire_geometry_reference.py) also cover reversed and parallel duplicates.

Duplicate conductors remain bad antenna models. This behavior exists to reproduce a historical calculation. See the [validation log](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/validation/log.md) before using such a model for design.

## Independent checks

The [51 control decks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_wire_geometry_reference.py) consist of 29 geometry cases and 22 [ground cases](terrain.md). Both verified Fortran executables read identical input bytes. The [checkpoint table](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/joins/wire-controls.tsv) records the first feed, first and last total gains and field counts. The native replay also checks every parsed table and the candidate's complete report under the existing acceptance criteria.

| Control | Segments | Feed impedance in Ω |
| --- | ---: | ---: |
| Three rotated dipoles | 21 | 122.51 + j57.3012 |
| Four mirrored dipoles | 28 | 103.448 + j99.5235 |
| Three rotated dipoles with patches | 21 | 122.146 + j54.7572 |
| Scale both dipoles and a patch with `GS 2 2 0.75 4` | 14 | 36.9681 − j208.568 |
| Two joined patches in each of three rotated cells | 21 | 300.551 + j602.36 |
| Single pole with `GE 1` and no electrical ground | 5 | 18.0294 − j457.709 |
| Three-way tap | 12 | 29.1176 − j25.9455 |
| Tap displaced by 30 μm | 12 | 29.1282 − j25.8971 |
| Four-way crossing | 16 | 118.262 − j102.451 |
| Collinear unequal radii with EK | 8 | 81.7991 + j12.9792 |
| Six explicit radials and a monopole | 28 | 37.8541 − j5.6848 |

All 102 comparisons passed. In each profile 21,756 of 21,759 printed fields matched exactly. The three differences were the two near-null cross-polar amplitudes around 10⁻¹⁰ and one associated phase differing by 0.01° in the explicit radial example.

Five geometry-only controls isolate segment order at a four-way junction, after a move, on rotated radials, after reflection and scaling, and at a tap on a moved wire. All 552 fields in these cases matched exactly in each profile. The four-way junction prints β = 0° on segment 7. Compensated summation of those same four ends can give 180°.

Of the [46 archived connection probes](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/joins/README.md), 39 reproduce the complete geometry section, including all 12 driven cases. Six fail in the original. One one-way connection can reach the original geometry report in one input order. Both orders are rejected here. The public [Tonna antenna](../tests/fixtures/public/funet-tonna.nec) preserves 361 segments and just two three-way junctions. The drive is tag 2, absolute segment 15. All 13,038 numeric cells matched the archived NEC2DX report, with a feed impedance of 11.7143 − j16.3378 Ω.

## Local checks

```sh
python -m unittest tests.test_wire_geometry tests.test_wire_shapes
```
