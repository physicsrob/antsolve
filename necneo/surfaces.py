"""NEC-2 direct surface construction and listing records.

DATAGN numbers the SP/SM declarations before CONECT replaces a patch at
a wire endpoint. Retain both numberings. PATCH defines two tangents even
for triangles and quadrilaterals. SUBPH always uses an equal-area square.
"""

from dataclasses import dataclass, replace
import math

from .kernels.profile import NEC2

Point = tuple[float, float, float]


def _cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


@dataclass(frozen=True)
class Patch:
    """Centre in metres, unit tangents, area in m² and normal orientation."""

    center: Point
    t1: Point
    t2: Point
    area: float
    sign: float = 1.0

    @property
    def normal(self) -> Point:
        return tuple(self.sign * x for x in _cross(self.t1, self.t2))


@dataclass(frozen=True)
class SurfaceGeometry:
    """Direct connections use one-based segment and first child patch IDs.

    The second entry is -1 at the start and +1 at the end of a segment.
    """

    patches: tuple[Patch, ...]
    connections: tuple[tuple[int, int, int], ...]
    symmetry: int = 0
    cell_patches: int = 0


@dataclass(frozen=True)
class _Face:
    kind: str
    first: Point
    second: Point
    third: Point | None = None
    fourth: Point | None = None
    grid: tuple[int, int] | None = None
    continuation_line: int | None = None


def _declarations(cards):
    """Yield a complete face or a geometry operation in input order."""
    from .program import DeckError, Unsupported

    cards = iter(cards)
    edge = None
    has_wires = False
    for card in cards:
        code = card.code
        if code == "GW":
            has_wires = True
        if code in ("GM", "GR", "GX"):
            if has_wires:
                raise Unsupported(card, "transformations after wire declarations")
            if card.ints[1] < 0 or (code == "GR" and not card.ints[1]):
                raise DeckError(card, "invalid geometry transformation count")
            yield card, None
        elif code == "GS":
            yield card, None
        if code not in ("SP", "SM", "SC"):
            edge = None
            continue
        i, j = card.ints
        first, second = card.reals[:3], card.reals[3:6]
        grid = line = None
        if code == "SC":
            if edge is None or i or j not in (1, 3):
                raise DeckError(card, "unexpected patch continuation")
            third, fourth = first, second
            first, second = edge
            kind = "R" if j == 1 else "Q"
        else:
            if code == "SM":
                if i <= 0 or j <= 0:
                    raise DeckError(card, "nonpositive patch grid dimensions")
                kind, grid = "R", (i, j)
            else:
                if i or j not in range(4):
                    raise DeckError(card, "invalid SP type or first integer")
                kind = "PRTQ"[j]
            if kind == "P":
                edge = None
                yield card, _Face(kind, first, second)
                continue
            continuation = next(cards, None)
            if continuation is None or continuation.code != "SC":
                raise DeckError(card, "missing SC after patch declaration")
            line = continuation.line
            third, fourth = continuation.reals[:3], continuation.reals[3:6]
        if kind == "R":
            fourth = tuple(a + c - b for a, b, c in zip(first, second, third, strict=True))
        edge = (fourth, third) if not grid and kind in ("R", "Q") else None
        yield card, _Face(kind, first, second, third, fourth, grid, line)


def _expand(card, face):
    """Construct the PATCH tangent frame and centre of each cell."""
    from .program import DeckError

    a, b, c, d = face.first, face.second, face.third, face.fourth
    if face.kind == "P":
        elevation, azimuth = (angle * NEC2.radians_per_degree for angle in b[:2])
        horizontal = math.cos(elevation)
        nx, ny = horizontal * math.cos(azimuth), horizontal * math.sin(azimuth)
        normal = (nx, ny, math.sin(elevation))
        length = math.sqrt(nx * nx + ny * ny)
        t1 = (1.0, 0.0, 0.0) if length < 1e-6 else (-ny / length, nx / length, 0.0)
        yield Patch(a, t1, _cross(normal, t1), b[2])
        return

    columns, rows = face.grid or (1, 1)
    u = tuple(x / columns for x in _minus(b, a))
    v = tuple(x / rows for x in _minus(c, b))
    normal = _cross(u, v)
    area = math.sqrt(_dot(normal, normal))
    length = math.sqrt(_dot(u, u))
    if not (0 < area < math.inf and 0 < length < math.inf):
        raise DeckError(card, "degenerate patch corners")
    normal = tuple(x / area for x in normal)
    t1 = tuple(x / length for x in u)
    t2 = _cross(normal, t1)
    if face.kind == "T":
        center = tuple((x + y + z) / 3 for x, y, z in zip(a, b, c, strict=True))
        yield Patch(center, t1, t2, area / 2)
    elif face.kind == "Q":
        # Two oriented triangles sharing the first-to-third diagonal.
        other = _cross(_minus(c, a), _minus(d, a))
        weight = math.sqrt(_dot(other, other))
        if weight == 0 or not _dot(normal, other) / weight > 0.9998:
            raise DeckError(card, "inconsistent quadrilateral normals")
        scale = 1 / (3 * (area + weight))
        center = tuple(
            (area * (w + x + y) + weight * (w + y + z)) * scale
            for w, x, y, z in zip(a, b, c, d, strict=True)
        )
        yield Patch(center, t1, t2, (area + weight) / 2)
    else:
        center = tuple(x + 0.5 * (y + z) for x, y, z in zip(a, u, v, strict=True))
        if not face.grid:
            yield Patch(center, t1, t2, area)
            return
        # The first SM count varies fastest. Preserve the listing's row stepping.
        start = _minus(_minus(center, u), v)
        for _ in range(rows):
            start = tuple(x + y for x, y in zip(start, v, strict=True))
            for col in range(1, columns + 1):
                p = tuple(x + col * y for x, y in zip(start, u, strict=True))
                yield Patch(p, t1, t2, area)


def _axes(mask):
    """REFLC visits Z first, doubling the current patch list at each plane."""
    return tuple(i for i, flag in ((2, mask % 10), (1, mask // 10 % 10), (0, mask // 100)) if flag)


def _multiplicity(card):
    count = card.ints[1]
    if card.code == "GX":
        return 2 ** len(_axes(count))
    return count + 1 if card.code == "GM" else count


def _move(card):
    """MOVE rotates X, then Y, then Z. Only the centre gets the translation."""
    x, y, z = (v * NEC2.radians_per_degree for v in card.reals[:3])
    sx, sy, sz = map(math.sin, (x, y, z))
    cx, cy, cz = map(math.cos, (x, y, z))
    rows = (
        (cz * cy, cz * sy * sx - sz * cx, cz * sy * cx + sz * sx),
        (sz * cy, sz * sy * sx + cz * cx, sz * sy * cx - cz * sx),
        (-sy, cy * sx, cy * cx),
    )
    return lambda v: tuple(_dot(v, row) for row in rows)


def _transform(card, patches, symmetry):
    """Append each generation to patches and return the new symmetry flag."""
    from .program import DeckError, Unsupported

    count = card.ints[1]
    if card.code == "GX":
        for axis in _axes(count):

            def reflect(v):
                return tuple(-x if i == axis else x for i, x in enumerate(v))

            for p in patches.copy():
                if abs(p.center[axis]) <= 1e-10:
                    raise DeckError(card, "patch centre lies in the plane of symmetry")
                patches.append(
                    Patch(reflect(p.center), reflect(p.t1), reflect(p.t2), p.area, -p.sign)
                )
        return 2 if count % 10 else int(bool(count))

    if card.code == "GM":
        # In-place MOVE after REFLC has different symmetry flags across builds.
        if not count and symmetry:
            raise Unsupported(card, "in-place GM with active symmetry")
        rotate = _move(card)
        shift = card.reals[3:6]

        def position(v):
            return tuple(x + d for x, d in zip(rotate(v), shift, strict=True))

        copies = max(1, count)
        symmetry = 0
    else:
        angle = NEC2.two_pi / count
        cosine, sine = math.cos(angle), math.sin(angle)

        def rotate(v):
            x, y, z = v
            return x * cosine - y * sine, x * sine + y * cosine, z

        position = rotate
        copies = count - 1
        symmetry = -1

    size = len(patches)
    for _ in range(copies):
        generation = [
            Patch(position(p.center), rotate(p.t1), rotate(p.t2), p.area, p.sign)
            for p in patches[-size:]
        ]
        if count:
            patches.extend(generation)
        else:
            patches[:] = generation
    return symmetry


def _children(patch):
    area = patch.area / 4
    offset = math.sqrt(area) / 2
    for dx, dy in ((offset, offset), (-offset, offset), (-offset, -offset), (offset, -offset)):
        center = tuple(
            x + dx * y + dy * z for x, y, z in zip(patch.center, patch.t1, patch.t2, strict=True)
        )
        yield replace(patch, center=center, area=area)


def _nodes(wires):
    """One node per wire boundary, including interior segment boundaries."""
    n = 0
    for wire in wires:
        step = tuple(x / wire.n for x in _minus(wire.b, wire.a))
        # CONECT uses L1 for both distances in its wire-to-patch search.
        tolerance = sum(map(abs, step)) * 0.001
        yield wire.a, tolerance, n + 1, -1
        for j in range(1, wire.n):
            p = tuple(x + j * y for x, y in zip(wire.a, step, strict=True))
            yield p, tolerance, n + j, 0
        n += wire.n
        yield wire.b, tolerance, n, 1


def _connect(patches, origins, wires, capacity):
    from .program import Unsupported

    nodes = tuple(_nodes(wires))
    output, connections = [], []
    used = set()

    def contacts(patch):
        x, y, z = patch.center
        for (a, b, c), tolerance, segment, side in nodes:
            if abs(a - x) + abs(b - y) + abs(c - z) <= tolerance:
                yield segment, side

    for patch, card in zip(patches, origins, strict=True):
        matches = list(contacts(patch))
        if not matches:
            output.append(patch)
            continue
        segment, side = matches[0]
        if not side or len(matches) > 1 or segment in used:
            raise Unsupported(card, "ambiguous wire-to-patch connection")
        if len(patches) + 3 * (len(connections) + 1) > capacity:
            raise Unsupported(card, "patch subdivision exceeds implementation limits")
        children = tuple(_children(patch))
        if any(match for child in children for match in contacts(child)):
            raise Unsupported(card, "wire contact on a subdivided patch")
        used.add(segment)
        connections.append((segment, side, len(output) + 1))
        output.extend(children)
    return tuple(output), tuple(connections)


def build_surfaces(cards, wires):
    """Expand geometry cards and join patches to the final, scaled wires."""
    from .program import DeckError, Unsupported

    capacity = (4096 - sum(w.n for w in wires)) // 2
    patches, origins = [], []
    symmetry = cell = 0
    for card, face in _declarations(cards):
        if card.code == "GS":
            scale = card.reals[0]
            if scale <= 0:
                raise DeckError(card, "invalid patch scale")
            for i, p in enumerate(patches):
                patches[i] = replace(
                    p, center=tuple(x * scale for x in p.center), area=p.area * (scale * scale)
                )
            changed = patches
        elif face is None:
            cell = len(patches)
            if not cell:
                raise DeckError(card, "no patches to transform")
            if cell * _multiplicity(card) > capacity:
                raise Unsupported(card, "patch expansion exceeds implementation limits")
            symmetry = _transform(card, patches, symmetry)
            origins.extend([card] * (len(patches) - cell))
            changed = patches
        else:
            symmetry = 0
            count = math.prod(face.grid or (1, 1))
            if len(patches) + count > capacity:
                raise Unsupported(card, "patch count exceeds implementation limits")
            changed = tuple(_expand(card, face))
            patches.extend(changed)
            origins.extend([card] * count)
        for p in changed:
            if p.area <= 0 or not all(map(math.isfinite, (*p.center, *p.t1, *p.t2, p.area))):
                raise DeckError(card, "invalid patch area or coordinates")
    if not patches:
        return SurfaceGeometry((), ())
    if wires:
        symmetry = 0
    final, contacts = _connect(patches, origins, wires, capacity)
    return SurfaceGeometry(final, contacts, symmetry, cell if symmetry else len(final))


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
    axes = "".join(" " + axis if i in _axes(count) else "  " for i, axis in enumerate("XYZ"))
    return (
        _row(f"      STRUCTURE REFLECTED ALONG THE AXES{axes}.  TAGS INCREMENTED BY{tag:5d}", 73),
    )


def patch_records(cards, layout="nec1981"):
    """Return surface and transformation records keyed by input line number."""
    records = {}
    number = 1
    for card, face in _declarations(cards):
        if card.code == "GS":
            continue
        if face is None:
            records[card.line] = _transformation_records(card, layout)
            number = (number - 1) * _multiplicity(card) + 1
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


def patch_data(patches):
    """Surface geometry after wire endpoint subdivision, in metres."""
    if not patches:
        return
    yield "\n\n\n\n" + " " * 44 + "- - - SURFACE PATCH DATA - - -\n"
    yield " " * 49 + "COORDINATES IN METERS\n"
    yield " PATCH     COORD. OF PATCH CENTER       UNIT NORMAL VECTOR      PATCH            COMPONENTS OF UNIT TANGENT VECTORS"
    yield "  NO.      X         Y         Z         X       Y       Z       AREA       X1      Y1      Z1       X2      Y2      Z2"
    for i, patch in enumerate(patches, 1):
        text = f" {i:4d}" + _xyz(patch.center, 10)
        text += " " + _xyz(patch.normal, 8, 4) + f"{patch.area:10.5f}"
        text += " " + _xyz(patch.t1, 8, 4) + " " + _xyz(patch.t2, 8, 4)
        yield _row(text, 120)


def patch_currents(patches, currents_xyz, wavelength, layout=None):
    """Both report layouts print current densities in A/m and centres in wavelengths."""
    from .pattern import phase_deg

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
