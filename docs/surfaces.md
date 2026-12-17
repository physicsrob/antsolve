# NEC-2 surface geometry and reports

The [geometry adapter](../necneo/surfaces.py) implements the direct construction rules of DATAGN, PATCH, CONECT and SUBPH in the [January 1981 listing](../compatibility/printed/README.md). Its output is the ordered list of patches and wire contacts used by the mixed solver. See [backend scope](backend.md) for supported excitations, environments and outputs.

## From geometry cards to patches

| Cards | NEC-2 convention |
| --- | --- |
| `SP 0 0` | Centre, normal elevation and azimuth in degrees, area. The normal's elevation is measured from the XY plane. The first tangent is horizontal, with +X used near a vertical normal. |
| `SP 0 1`, `SC` | Rectangle from three consecutive corners. The fourth is the first plus the third minus the second. |
| `SP 0 2`, `SC` | Triangle. The centre is the mean of its three corners. |
| `SP 0 3`, `SC` | Quadrilateral. Split along the first-to-third diagonal to obtain the area-weighted centre. The two triangle normals must have dot product greater than 0.9998. |
| Further `SC 0 1` or `SC 0 3` | Continue a rectangle or quadrilateral strip using the previous fourth and third corners as the new first and second. |
| `SM nx ny`, `SC` | Mesh a rectangle into `nx × ny` cells. The first index runs fastest from corner one towards corner two. |
| `GS` | Scale existing centres by the factor and areas by its square. Subsequent declarations use their own coordinates. |

For corner-defined faces, the first tangent points along the first edge. The ordered cross product of consecutive edges determines the normal. The second tangent is the normal crossed with the first tangent. Reversing the corners changes the local frame. Each patch contributes two unknowns. The geometry adapter checks the limit of 4,096 wire segments plus twice the final patch count before matrix allocation.

### Contact example

In the [direct cube fixtures](../compatibility/patch_join/README.md), the vertical wire starts or ends at the centre of the second face, at (0, 0, 1) m. NEC-2 replaces that face by four patches. The declared third face becomes patch 6 in the geometry table. The touching wire end prints **10002**, equal to 10,000 plus the first child ID.

A wire endpoint qualifies if the sum of absolute coordinate differences to the centre is at most 0.001 times the sum of absolute segment displacements. Each child has one quarter the original area. Its offsets along the two tangents have magnitude one quarter of the square root of the original area, in the order (+,+), (−,+), (−,−), (+,−). This equal-area square construction also applies to nonsquare faces.

`SurfaceGeometry.connections` records the one-based segment, the side (−1 for its start, +1 for its end), and the one-based first child. The adapter rejects ambiguous contacts, including a wire's interior node on a face centre, duplicate attachments to a segment and contact with a resulting child. Saved Green's function attachments follow a different numbering rule and are outside direct construction.

## Independent checks

The [reader](../compatibility/surface_reports.py) keeps the submitted specification, totals, headings and units in the listing layout. It decodes two 120-column tables.

| Table | Fields in order |
| --- | --- |
| `patch` | ID, centre XYZ in metres, normal XYZ, area in m², first and second tangent XYZ |
| `patch_current` | ID on a separate record, centre XYZ in wavelengths, magnitude and phase for each tangent, real and imaginary parts for X, Y and Z |

Current densities use A/m and phases use degrees. Each solution has one surface current table, including when the wire current table is suppressed. The reader checks row IDs and counts, matches each table to its trigger and frequency, and retains the original column boundaries. `formats_match` checks the printed decimal places and exponent spelling separately.

The offline tests cover [ten public Delaware geometries](../compatibility/models/README.md), including three whose incident-wave inputs are used for geometry alone. The four direct cube cases test subdivision, orientation, downstream IDs and the gap control. From the repository root, run

```sh
python -m unittest tests.test_surface_adapter tests.test_surface_adapter_reports
```

The geometry comparison used both the January 1981 reconstruction and NEC2DX. All ten Delaware cases reproduced the native patch specification, totals and geometry rows in both layouts. The direct cube geometries also matched the fixed-reader NEC2DX control. Six additional small geometry probes in both primary builds checked strip continuation, scaling, two contacts, the distance threshold on either side, and subdivision of a nonsquare rectangle. The independent reader checked 771 geometry rows and 963 current rows in 26 mixed listings from the Delaware and direct cube studies. The writer reproduced all 963 printed patch centres in wavelengths. These counts include repeated inputs across builds and frequencies. They establish reader coverage and direct geometry compatibility. Solver agreement is evaluated separately.
