# Wire geometry compatibility

Use the interpreted model from `parse_program` when segment order, junctions and legacy ground flags matter. A direct low-level `Plan` takes already resolved spans. It assumes fixed topology during subsequent numerical evaluations.

## Arcs, tapers and helices

The [wire routines](../antsolve/wire_shapes.py) expand these declarations
into straight segments before applying transforms, scaling and `GE`
connections. The tag and segment order determine where sources and
loads go. Check the segmentation table for the final dimensions in metres.

| Input | Geometry |
| --- | --- |
| `GA tag n radius start end wire_radius` | An arc of `n` chords in the XZ plane. Angles are in degrees from +X toward +Z. Both increasing and decreasing angles work. A full circle joins through the ordinary GE connection rule. |
| `GW tag n x1 y1 z1 x2 y2 z2 0` then `GC 0 0 ratio r1 r2` | A straight wire with a geometric progression of segment lengths and another progression of segment radii. A blank GW radius also requests a taper. The final segment ends at the stated endpoint. |
| `GH tag n spacing length a1 b1 a2 b2 wire_radius` | A helix or tapered spiral in the NEC2DX free-field profile. The start and end semiaxes are `a1,b1` and `a2,b2`. The axial coordinate always increases. A negative length swaps X and Y. The 1981 fixed-column profile has no GH. |

`GA` reads four real fields. Use a nonzero span below 360.00001° in
magnitude and at least three chords for a full circle. `GC` reads three
real fields and must immediately follow its `GW`. Use at least two
segments, positive radii and a positive ratio. A ratio within 10⁻⁶ of
unity gives uniform lengths. Extra real fields on either card are ignored.

For `GH` supply nonzero spacing and length, positive X semiaxes and
wire radius, and nonnegative Y semiaxes. When `a1 = a2`, a zero `b1`
defaults to `a1` and `b2` is unused. Otherwise a zero `b2` defaults to
`a2` and `b1` stays as given. The cone angle in the listing is in
radians. See the [worked shape comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/wire-shapes.md).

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

A repeated conductor can make an antenna model meaningless even when
the listing matches NEC-2. In the public xnec2c `airplane.nec` example,
one segment appears twice in opposite directions. During matrix assembly,
if both ends share a neighbour, `SBF` returns the last matching contribution
twice. During current reconstruction, `TBF` keeps the two contributions
separate. The [compatibility kernel](../antsolve/kernels/wire.py) preserves
that distinction. Check the segmentation table for overlaps before using
any such result for design.

## Independent checks

The [geometry and ground controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/joins/wire-controls.tsv) include
the following comparisons with both Fortran readers. The two tap cases
illustrate how a change inside the connection tolerance can still affect
the impedance.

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

All 102 comparisons passed. For a description of the exact printed
differences and the connection probes, see the
[original comparison](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/wire-geometry.md#independent-checks).

## Local checks

```sh
python -m unittest tests.test_wire_geometry tests.test_wire_shapes
```
