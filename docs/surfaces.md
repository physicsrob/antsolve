# NEC-2 surface geometry and reports

The [geometry adapter](../antsolve/surfaces.py) implements the direct construction rules of DATAGN, PATCH, CONECT and SUBPH in the [January 1981 listing](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md). Its output is the ordered list of patches and wire contacts used by the [mixed solver](#mixed-wires-and-patches). See [backend scope](backend.md) for supported excitations, environments and outputs.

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

`GM`, `GR` and `GX` can transform existing patches and wires together. For example, a `GR` after both `GW` and `SP` can repeat the contacts in each rotated cell. The adapter rejects an in-place move with active symmetry. In a small probe with two reflection planes followed by a tilted move, January 1981 cleared the symmetry flag while NEC2DX retained the cell and reported a flag of 6. Both rejected and accepted cases have [regression tests](../tests/test_surface_adapter_symmetry.py).

The [sphere](../tests/fixtures/public/guide09.nec) starts with ten patches, expands to eighty with `GX 0 111` and retains a ten-patch cell after scaling. The [cylinder](../tests/fixtures/public/guide06.nec) uses a 30° copy and sixfold rotation, then adds two end patches and two wires. Additional declarations clear the symmetry flag. The second and forty-ninth patches touch wires. After subdivision, the contacts start at patches 2 and 52 among 56 total.

### Contact example

In the [direct cube fixtures](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/patch_join/README.md), the vertical wire starts or ends at the centre of the second face, at (0, 0, 1) m. NEC-2 replaces that face by four patches. The declared third face becomes patch 6 in the geometry table. The touching wire end prints **10002**, equal to 10,000 plus the first child ID.

A wire endpoint qualifies if the sum of absolute coordinate differences to the centre is at most 0.001 times the sum of absolute segment displacements. Each child has one quarter the original area. Its offsets along the two tangents have magnitude one quarter of the square root of the original area, in the order (+,+), (−,+), (−,−), (+,−). This equal-area square construction also applies to nonsquare faces.

`SurfaceGeometry.connections` records the one-based segment, the side (−1 for its start, +1 for its end), and the one-based first child. The adapter rejects ambiguous contacts, including a wire's interior node on a face centre, duplicate attachments to a segment and contact with a resulting child. Saved Green's function attachments follow a different numbering rule and are outside direct construction.

For a repeated cell, `SUBPH` increases the patch count in the original cell by three per contact. A cell containing two contacted faces and one unconnected face therefore has nine patches after subdivision. Three rotational copies yield 27 patches and repeat the same attachment order. The [geometry controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_wire_geometry_reference.py) cover rotation and reflection with one and two contacts.

## Mixed wires and patches

For `n` wire segments and `m` expanded patches the
[mixed matrix](../antsolve/kernels/mixed.py) has order `n + 2m`.
Wire equations come first. Each patch contributes sources along its
tangents `(T1, T2)` and tests along `−s(T2, T1)`, where reflection reverses
the orientation sign `s`. A [plane wave](incident-reports.md) can also
excite a surface by itself.

| Test | Wire source | Surface source |
| --- | --- | --- |
| Axial E at the wire center | CMWW with the connected wire basis, loading and contact correction | CMSW using UNERE, with direct contact terms from PCINT |
| Tangential H at the patch center | CMWS using HSFLD, with the wire basis mapped into its supported segments | CMSS using HINTG and a local jump of −½ and +½ on the paired diagonal |

Wire and patch equations test different fields, so transposing one
coupling block cannot give the other. The [backend](backend.md) returns
centre currents on wires in amperes. Each row of `solution.patch_currents`
is a Cartesian vector `J₁ T1 + J₂ T2` in A/m.

At a [contact](#contact-example), NEC-2 integrates the direct field on
the original square using a 10 × 10 midpoint rule. Eight terms interpolate
the two tangent components on each of the four children. A ninth uses
the signed wire basis at the connected end to correct the diagonal.
Reversing the wire reverses this sign. Other wire observations and the
images use regular patch fields. `EK` is unsupported at a patch connection.

Even with `GN 2` only the wire electric interaction uses the
[Sommerfeld correction](ground.md). The patch interactions retain the
reflection approximation. Far fields add coherently. For magnetic near
fields [the two readers differ](ground.md#near-fields). A [network](networks.md)
acts on wire terminals and can reuse the full factorization.

## Independent checks

In a [wire and cube example](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/mixed-controls.md) two 0.94 m dipoles
flank a 0.20 m cube. At 149.9 MHz NEC-2 uses a 2 m wavelength. Divide
coordinates by two and **areas by four**. In free space both readers give
81.2277 − j16.8886 Ω. Across [13 unrounded comparisons](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/mixed.md#verification)
the largest absolute impedance difference from the 1981 reconstruction
was below 3.52 × 10⁻¹⁰ Ω. These comparisons test implementation agreement.
The [antenna experiments](accuracy.md) address physical accuracy.

In the listing, look for the different length units in the two tables.

| Table | Fields in order |
| --- | --- |
| `patch` | ID, centre XYZ in metres, normal XYZ, area in m², first and second tangent XYZ |
| `patch_current` | ID on a separate record, centre XYZ in wavelengths, magnitude and phase for each tangent, real and imaginary parts for X, Y and Z |

Current densities use A/m and phases use degrees. Suppressing the wire
current table leaves the patch table in place.

```sh
python -m unittest tests.test_surface_adapter tests.test_surface_adapter_symmetry tests.test_mixed
```
