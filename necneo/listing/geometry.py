"""DATAGN construction records, connections and segment and patch tables."""

import math
from math import atan, cos, sqrt

from ..geometry import endpoints, segment_rows
from ..pattern import phase_deg
from ..surfaces import _declarations, _dot
from ..transforms import axes, multiplicity
from ..wire_shapes import _HELIX_PI


def _helix_records(card):
    spacing, length, a1, b1, a2, b2, _ = card.reals
    if a2 != a1:
        angle = atan(a2 / (abs(length) + abs(length) * a1 / (a2 - a1)))
        yield f"     THE CONE ANGLE OF THE SPIRAL IS{angle:10.4f}"
        return
    pi = _HELIX_PI
    if not b1 or a1 == b1:
        diameter = 2 * a1
        pitch = atan(spacing / (pi * diameter))
        turn = diameter * pi / cos(pitch)
        pitch = 180 * pitch / pi
    else:
        # Match the printed HELIX expression, including multiplication by
        # the major diameter inside the square root.
        major, minor = 2 * max(a1, b1), 2 * min(a1, b1)
        diameter = sqrt((major**2 + minor**2) / 2 * major)
        turn = 2 * pi * diameter
        pitch = 180 / pi * atan(spacing / (pi * diameter))
    yield f"     THE PITCH ANGLE IS{pitch:10.4f}"
    yield f"     THE LENGTH OF WIRE/TURN IS{turn:10.4f}"


def wire_records(card, number, first):
    """DATAGN records the raw shape once, even after expansion or scaling."""
    f = card.reals
    if card.code == "GC":
        yield f"         ABOVE WIRE IS TAPERED.  SEG. LENGTH RATIO ={f[0]:9.5f}"
        yield f"                                 RADIUS FROM{f[1]:9.5f} TO{f[2]:9.5f}"
        return
    tag, count = card.ints
    row = f" {number:5d}"
    if card.code == "GA":
        row += f"  ARC RADIUS ={f[0]:9.5f}  FROM{f[1]:8.3f} TO{f[2]:8.3f} DEGREES"
        row += " " * 11 + f"{f[3]:11.5f}  "
    elif card.code == "GH":
        yield f"     HELIX STRUCTURE-   AXIAL SPACING BETWEEN TURNS ={f[0]:8.3f} TOTAL AXIAL LENGTH ={f[1]:8.3f}"
        row += "  RADIUS OF HELIX =" + "".join(f"  {v:8.3f}" for v in f[2:6])
        row += " " * 7 + f"{f[6]:11.5f}   "
    else:
        row += "".join(f"{x:11.5f}" for x in f[:3])
        row += " " + "".join(f"{x:11.5f}" for x in f[3:]) + "  "
    row += f"{count:5d}    {first:5d} {first+count-1:5d}   {tag:5d}"
    if len(row) != 114:
        raise ValueError("wire specification overflow")
    yield row
    if card.code == "GH":
        yield from _helix_records(card)


def _row(text, width):
    if len(text) != width:
        raise ValueError("surface listing row overflow")
    return text


def _xyz(point, width=11, precision=5):
    return "".join(f"{x:{width}.{precision}f}" for x in point)


def _transformation_records(card, layout):
    tag, count = card.ints
    if card.code == "GM":
        return (
            "      THE STRUCTURE HAS BEEN MOVED, MOVE DATA CARD IS -",
            _row(f"      {tag:3d}{count:5d}" + _xyz(card.reals, 10), 84),
        )
    if card.code == "GR":
        labels = "LABLES" if layout == "nec1981" else "LABELS"
        return (
            _row(
                f"      STRUCTURE ROTATED ABOUT Z-AXIS{count:3d} TIMES.  {labels} INCREMENTED BY{tag:5d}",
                74,
            ),
        )
    labels = "".join(" " + axis if i in axes(count) else "  " for i, axis in enumerate("XYZ"))
    return (
        _row(f"      STRUCTURE REFLECTED ALONG THE AXES{labels}.  TAGS INCREMENTED BY{tag:5d}", 73),
    )


def patch_records(cards, layout="nec1981", *, saved_count=0):
    """Return surface and transformation records keyed by input line number."""
    records = {}
    number = saved_count + 1
    for card, face in _declarations(cards, expanded_wires=True):
        if card.code == "GS":
            continue
        if face is None:
            records[card.line] = _transformation_records(card, layout)
            number = (number - saved_count - 1) * multiplicity(card) + saved_count + 1
            continue
        x, y, z = face.first
        first = f" {number:5d}{face.kind}{x:10.5f}{y:11.5f}{z:11.5f} " + _xyz(face.second)
        if face.grid:
            nx, ny = face.grid
            first += f"     SURFACE -{nx:4d} BY{ny:3d} PATCHES"
        records[card.line] = (_row(first, 105 if face.grid else 73),)
        if face.third is not None:
            second = _row("      " + _xyz(face.third) + " " + _xyz(face.fourth), 73)
            if face.continuation_line is None:
                records[card.line] += (second,)
            else:
                records[face.continuation_line] = (second,)
        number += math.prod(face.grid or (1, 1))
    return records


def patch_total(patches, cell_patches=0, symmetry=0):
    m = len(patches)
    cell = cell_patches or m
    total = f"   TOTAL PATCHES USED={m:5d}      NO. PATCHES IN A SYMMETRIC CELL={cell:5d}"
    if cell < m:
        order = m // cell
        if symmetry < 0:
            total += f"\n STRUCTURE HAS{order:4d} FOLD ROTATIONAL SYMMETRY\n"
        else:
            total += f"\n STRUCTURE HAS{order.bit_length() - 1:2d} PLANES OF SYMMETRY\n"
    return total


def patch_data(patches, suppressed=()):
    """Surface geometry after wire endpoint subdivision, in metres."""
    if not patches:
        return
    yield "\n\n\n\n" + " " * 44 + "- - - SURFACE PATCH DATA - - -\n"
    yield " " * 49 + "COORDINATES IN METERS\n"
    yield " PATCH     COORD. OF PATCH CENTER       UNIT NORMAL VECTOR      PATCH            COMPONENTS OF UNIT TANGENT VECTORS"
    yield "  NO.      X         Y         Z         X       Y       Z       AREA       X1      Y1      Z1       X2      Y2      Z2"
    for i, patch in enumerate(patches, 1):
        center = (
            _xyz(patch.center[:2], 10) + "*" * 10 if i in suppressed else _xyz(patch.center, 10)
        )
        text = f" {i:4d}" + center
        text += " " + _xyz(patch.normal, 8, 4) + f"{patch.area:10.5f}"
        text += " " + _xyz(patch.t1, 8, 4) + " " + _xyz(patch.t2, 8, 4)
        yield _row(text, 120)


def patch_currents(patches, currents_xyz, wavelength, layout=None):
    """Both report layouts print current densities in A/m and centres in wavelengths."""

    if not patches:
        return
    yield "\n\n\n\n" + " " * 41 + "- - - - SURFACE PATCH CURRENTS - - - -\n"
    yield " " * 50 + "DISTANCE IN WAVELENGTHS"
    yield " " * 50 + "CURRENT IN AMPS/METER\n"
    yield "                            - - SURFACE COMPONENTS - -                   - - - RECTANGULAR COMPONENTS - - -"
    yield "      PATCH CENTER      TANGENT VECTOR 1   TANGENT VECTOR 2           X                   Y                   Z"
    yield "     X      Y      Z     MAG.       PHASE   MAG.       PHASE    REAL      IMAG.     REAL      IMAG.     REAL      IMAG. "
    for i, (patch, vector) in enumerate(zip(patches, currents_xyz, strict=True), 1):
        yield f" {i:4d}"
        row = " " + _xyz((x / wavelength for x in patch.center), 7, 3)
        xyz = tuple(map(complex, vector))
        for tangent in (patch.t1, patch.t2):
            component = _dot(xyz, tangent)
            row += f"{abs(component):11.4E}{float(phase_deg(component)):8.2f}"
        for value in xyz:
            row += f"{value.real:10.2E}{value.imag:10.2E}"
        yield _row(row, 120)


def geometry_records(
    model, cards, ground_flag, layout="nec1981", *, saved_count=0, saved_patches=0, extension=()
):
    """Print wires as submitted, then physical midpoints after any scaling."""
    yield "\n\n\n\n" + " " * 33 + "- - - STRUCTURE SPECIFICATION - - -\n"
    yield " " * 37 + "COORDINATES MUST BE INPUT IN"
    yield " " * 37 + "METERS OR BE SCALED TO METERS"
    yield " " * 37 + "BEFORE STRUCTURE INPUT IS ENDED\n\n"
    yield "  WIRE                                                                               NO. OF    FIRST  LAST     TAG"
    yield "  NO.        X1         Y1         Z1          X2         Y2         Z2      RADIUS   SEG.     SEG.   SEG.     NO."
    n = k = 0
    declared = []
    for wire in model.wires:
        if n >= saved_count and not wire.generated:
            declared.append(n + 1)
        n += wire.n
    patch_lines = patch_records(cards, layout, saved_count=saved_patches)
    for card in cards:
        if card.code == "GF":
            continue
        if card.code in ("SP", "SM", "SC", "GM", "GR", "GX"):
            yield from patch_lines[card.line]
            continue
        if card.code == "GS":
            yield f"      STRUCTURE SCALED BY FACTOR{card.reals[0]:10.5f}"
            continue
        if card.code != "GC":
            k += 1
        yield from wire_records(card, k, declared[k - 1])
    if k != len(declared):
        raise AssertionError("inconsistent expanded geometry")
    if ground_flag:
        yield "\n   GROUND PLANE SPECIFIED."
    if ground_flag == 1:
        yield "\n   WHERE WIRE ENDS TOUCH GROUND, CURRENT WILL BE INTERPOLATED TO IMAGE IN GROUND PLANE.\n"
    yield f"\n   TOTAL SEGMENTS USED={n:5d}     NO. SEG. IN A SYMMETRIC CELL={model.cell_n:5d}     SYMMETRY FLAG={model.symmetry:3d}"
    if model.patches:
        yield patch_total(model.patches, model.cell_patches, model.symmetry)
    elif model.cell_n and model.cell_n < n:
        order = n // model.cell_n
        if model.symmetry < 0:
            yield f" STRUCTURE HAS{order:4d} FOLD ROTATIONAL SYMMETRY\n"
        else:
            yield f" STRUCTURE HAS{order.bit_length()-1:2d} PLANES OF SYMMETRY\n"
    if not n:
        yield from patch_data(model.patches, model.suppressed_patches)
        yield from extension
        yield "\n\n\n\n\n"
        return
    yield "\n\n         - MULTIPLE WIRE JUNCTIONS -"
    yield " JUNCTION    SEGMENTS  (- FOR END 1, + FOR END 2)"
    ends, junctions = endpoints(model)
    if not junctions:
        yield "  NONE"
    for k, group in enumerate(junctions, 1):
        for start in range(0, len(group), 20):
            label = f" {k:5d}     " if start == 0 else " " * 11
            yield label + "".join(f"{v:5d}" for v in group[start : start + 20])
    yield "\n\n\n\n" + " " * 33 + "- - - - SEGMENTATION DATA - - - -\n"
    yield " " * 40 + "COORDINATES IN METERS\n"
    yield " " * 25 + "I+ AND I- INDICATE THE SEGMENTS BEFORE AND AFTER I\n\n"
    yield "  SEG.   COORDINATES OF SEG. CENTER     SEG.     ORIENTATION ANGLES    WIRE    CONNECTION DATA   TAG"
    yield "  NO.       X         Y         Z       LENGTH     ALPHA     BETA      RADIUS    I-   I    I+    NO."
    for *geometry, previous, number, following, tag in segment_rows(model, ends):
        row = f" {number:5d}" + "".join(f"{x:10.5f}" for x in geometry[:4])
        row += " " + "".join(f"{x:10.5f}" for x in geometry[4:])
        row += f" {previous:5d}{number:5d}{following:5d}  {tag:5d}"
        if len(row) != 100:
            raise ValueError("segmentation row overflow")
        yield row
    yield from patch_data(model.patches, model.suppressed_patches)
    yield from extension
    yield "\n\n\n\n\n"
