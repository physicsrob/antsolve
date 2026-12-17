"""Render the segment topology used by the solver, without reconnecting wires."""

from math import asin, atan2, sqrt

from .kernels import links
from .kernels.profile import NEC2
from .surfaces import patch_data, patch_records, patch_total


def endpoints(model):
    """Convert the kernel's adjacency lists to signed 1-based continuation indices."""
    # The old output follows the next segment at a junction in cyclic segment
    # order. A negative sign means that the same ends of two segments meet.
    ends = {(i, side): [] for i in range(model.n) for side in (-1, 1)}
    for neighbours, sides, opposite in links(model):
        for i, (j, s, u) in enumerate(zip(neighbours, sides, opposite, strict=True)):
            if s:
                ends[i, int(s)].append((int(j), int(u)))
    result, junctions = {}, {}
    for (i, s), group in ends.items():
        if group:
            j, u = min(group, key=lambda pair: (pair[0] - i) % model.n)
            result[i, s] = (j + 1) * (-1 if u == s else 1)
            if len(group) > 1:
                node = sorted([(i, s), *group])
                signed = tuple(side * (index + 1) for index, side in node)
                junctions[signed] = None
        else:
            result[i, s] = 0
    for segment, side, first_patch in model.patch_connections:
        result[segment - 1, side] = 10000 + first_patch
    return result, tuple(junctions)


def segment_data(model):
    """DATAGN wire, centre in metres, unit direction and length in metres."""
    for wire in model.wires:
        step = tuple((b - a) / wire.n for a, b in zip(wire.a, wire.b, strict=True))
        start = wire.a
        for j in range(wire.n):
            stop = (
                wire.b
                if j + 1 == wire.n
                else tuple(x + d for x, d in zip(start, step, strict=True))
            )
            dx, dy, dz = (b - a for a, b in zip(start, stop, strict=True))
            center = tuple((a + b) * 0.5 for a, b in zip(start, stop, strict=True))
            squared = dx * dx + dy * dy + dz * dz
            length = sqrt(squared)
            if not length:
                raise ValueError("degenerate segment")
            # DATAGN applies a final Newton step before computing direction.
            length = (squared / length + length) * 0.5
            direction = (dx / length, dy / length, max(-1.0, min(dz / length, 1.0)))
            yield wire, center, direction, length
            start = stop


def segment_rows(model, ends=None):
    """Yield geometry in metres, angles in degrees and the signed ICON values.

    Each row is x, y, z, length, alpha, beta, radius, previous, number,
    following and tag. The previous and following numbers are signed.
    """
    if ends is None:
        ends, _ = endpoints(model)
    for k, (wire, center, direction, length) in enumerate(segment_data(model)):
        dx, dy, dz = direction
        alpha = asin(dz) * NEC2.degrees_per_radian
        beta = atan2(dy, dx) * NEC2.degrees_per_radian if dx or dy else 0.0
        yield (*center, length, alpha, beta, wire.radius, ends[k, -1], k + 1, ends[k, 1], wire.tag)


def geometry_records(model, cards, ground_flag, layout="nec1981", *, saved_count=0, extension=()):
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
    patch_lines = patch_records(cards, layout)
    for card in cards:
        if card.code == "GF":
            continue
        if card.code in ("SP", "SM", "SC", "GM", "GR", "GX"):
            yield from patch_lines[card.line]
            continue
        if card.code == "GS":
            yield f"      STRUCTURE SCALED BY FACTOR{card.reals[0]:10.5f}"
            continue
        first = declared[k]
        k += 1
        tag, count = card.ints
        row = f" {k:5d}" + "".join(f"{x:11.5f}" for x in card.reals[:3])
        radius = card.reals[6]
        row += " " + "".join(f"{x:11.5f}" for x in (*card.reals[3:6], radius))
        row += f"  {count:5d}    {first:5d} {first+count-1:5d}   {tag:5d}"
        if len(row) != 114:
            raise ValueError("wire specification overflow")
        yield row
    if k != len(declared):
        raise AssertionError("inconsistent expanded geometry")
    if ground_flag == 1:
        yield "\n   GROUND PLANE SPECIFIED."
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
        yield from patch_data(model.patches)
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
    yield from patch_data(model.patches)
    yield from extension
    yield "\n\n\n\n\n"
