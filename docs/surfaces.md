# NEC-2 surface geometry and reports

The [geometry adapter](../antsolve/surfaces.py) implements the direct construction rules of DATAGN, PATCH, CONECT and SUBPH in the [January 1981 listing](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md). Its output is the ordered list of patches and wire contacts used by the [mixed solver](mixed.md). See [backend scope](backend.md) for supported excitations, environments and outputs.

## Which surfaces work

This page covers historical NEC-2 patches. [Antsolve's Python surface
calculation](assemblies.md) uses triangles for open metal sheets and
dielectric boundaries and circular cross sections for bent conductors.
Deck input keeps the patch equation.

The patch equation needs an outward-facing closed boundary around a
nonzero volume. A perfect ground plane can complete the boundary by
reflection. For a thin sheet or reflector use a wire grid, as described
in [NEC-2 Part III, section II](https://www.nec2.org/part_3/secii.html).

Antsolve checks two consequences of the divergence theorem before solving.
The area-weighted normals must sum to zero. The sum of the outer products
of patch centers and area-weighted normals must be a positive multiple of
the identity, with enclosed volume as the multiplier. The tests allow for
coordinate rounding. They can detect a missing face or a sheet without
reconstructing edges. Passing both tests cannot prove the surface is closed.
A failed check emits `antsolve.AccuracyWarning` and preserves the requested
geometry. Compatibility mode preserves the historical behavior.

In the [reflector experiment](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/solvers/default/README.md#open-reflector)
neither solver recovered the missing power by refining the sheet.

## From geometry cards to patches

| Cards | NEC-2 convention |
| --- | --- |
| `SP 0 0` | Centre, normal elevation and azimuth in degrees, area. The normal's elevation is measured from the XY plane. The first tangent is horizontal, with +X used near a vertical normal. |
| `SP 0 1`, `SC` | Rectangle from three consecutive corners. The fourth is the first plus the third minus the second. |
| `SP 0 2`, `SC` | Triangle. The centre is the mean of its three corners. |
| `SP 0 3`, `SC` | Quadrilateral. Split along the first-to-third diagonal to obtain the area-weighted centre. The two triangle normals must have dot product greater than 0.9998. |
| Further `SC 0 1` or `SC 0 3` | Continue a rectangle or quadrilateral strip using the previous fourth and third corners as the new first and second. |
| `SM nx ny`, `SC` | Mesh a rectangle into `nx × ny` cells. The first index runs fastest from corner one towards corner two. |
| `GM tag n` | Rotate around X, Y, then Z in degrees, and translate the centres. Zero moves the patches in place. A positive count adds that many copies, each transformed from the preceding generation. |
| `GR tag n` | Rotate around Z in increments of 360° divided by `n`. The total count includes the original cell. |
| `GX tag xyz` | Nonzero digits select the axes. Reflect Z, then Y, then X, doubling the existing set at each selected axis. Reflect both tangents and reverse the sign used to calculate the normal. |
| `GS` | Scale existing centres by the factor and areas by its square. Subsequent declarations use their own coordinates. |

For corner-defined faces, the first tangent points along the first edge. The ordered cross product of consecutive edges determines the normal. The second tangent is the normal crossed with the first tangent. Reversing the corners changes the local frame. Each patch contributes two unknowns. The geometry adapter checks the limit of 4,096 wire segments plus twice the final patch count before matrix allocation.

### Symmetry and declaration order

`GM`, `GR` and `GX` operate on existing patches before the first wire declaration. The adapter rejects an in-place move with active symmetry. In a small probe with two reflection planes followed by a tilted move, January 1981 cleared the symmetry flag while NEC2DX retained the cell and reported a flag of 6. Both rejected and accepted cases have [regression tests](../tests/test_surface_adapter_symmetry.py).

The [sphere](../tests/fixtures/public/guide09.nec) starts with ten patches, expands to eighty with `GX 0 111` and retains a ten-patch cell after scaling. The [cylinder](../tests/fixtures/public/guide06.nec) uses a 30° copy and sixfold rotation, then adds two end patches and two wires. Additional declarations clear the symmetry flag. The second and forty-ninth patches touch wires. After subdivision, the contacts start at patches 2 and 52 among 56 total.

### Contact example

In the [direct cube fixtures](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/patch_join/README.md), the vertical wire starts or ends at the centre of the second face, at (0, 0, 1) m. NEC-2 replaces that face by four patches. The declared third face becomes patch 6 in the geometry table. The touching wire end prints **10002**, equal to 10,000 plus the first child ID.

A wire endpoint qualifies if the sum of absolute coordinate differences to the centre is at most 0.001 times the sum of absolute segment displacements. Each child has one quarter the original area. Its offsets along the two tangents have magnitude one quarter of the square root of the original area, in the order (+,+), (−,+), (−,−), (+,−). This equal-area square construction also applies to nonsquare faces.

`SurfaceGeometry.connections` records the one-based segment, the side (−1 for its start, +1 for its end), and the one-based first child. The adapter rejects ambiguous contacts, including a wire's interior node on a face centre, duplicate attachments to a segment and contact with a resulting child. Saved Green's function attachments follow a different numbering rule and are outside direct construction.

For a repeated cell, `SUBPH` increases the patch count in the original cell by three per contact. A cell containing two contacted faces and one unconnected face therefore has nine patches after subdivision. Three rotational copies yield 27 patches and repeat the same attachment order. The [geometry controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_wire_geometry_reference.py) cover rotation and reflection with one and two contacts.

## Independent checks

The [reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/surface_reports.py) keeps the submitted specification, totals, headings and units in the listing layout. It decodes two 120-column tables.

| Table | Fields in order |
| --- | --- |
| `patch` | ID, centre XYZ in metres, normal XYZ, area in m², first and second tangent XYZ |
| `patch_current` | ID on a separate record, centre XYZ in wavelengths, magnitude and phase for each tangent, real and imaginary parts for X, Y and Z |

Current densities use A/m and phases use degrees. Each solution has one surface current table, including when the wire current table is suppressed. The reader checks row IDs and counts, matches each table to its trigger and frequency, and retains the original column boundaries. `formats_match` checks the printed decimal places and exponent spelling separately.

The offline tests cover [ten public Delaware geometries](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/models/README.md) and both transformed guide examples. The four direct cube cases test subdivision, orientation, downstream IDs and the gap control. From the repository root, run

```sh
python -m unittest tests.test_surface_adapter tests.test_surface_adapter_symmetry tests.test_mixed
```
The geometry comparison used both the January 1981 reconstruction and NEC2DX. All ten Delaware cases reproduced the native patch specification, totals and geometry rows in both layouts. The direct cube geometries also matched the fixed-reader NEC2DX control. Six additional small geometry probes in both primary builds checked strip continuation, scaling, two contacts, the distance threshold on either side, and subdivision of a nonsquare rectangle. The independent reader checked 771 geometry rows and 963 current rows in 26 mixed listings from the Delaware and direct cube studies. The writer reproduced all 963 printed patch centres in wavelengths. These counts include repeated inputs across builds and frequencies. They establish reader coverage and direct geometry compatibility. Solver agreement is evaluated separately.
