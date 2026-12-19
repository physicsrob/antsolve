"""NEC-2 surface construction and patch contacts.

DATAGN numbers the SP/SM declarations before CONECT replaces a patch at
a wire endpoint. Retain both numberings. PATCH defines two tangents even
for triangles and quadrilaterals. SUBPH always uses an equal-area square.
"""

import math
from dataclasses import dataclass, replace

from .cards import DeckError, Unsupported
from .kernels.profile import NEC2
from .model import Patch, Point, _cross
from .transforms import axes, multiplicity, rotation


def _minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


@dataclass(frozen=True)
class SurfaceGeometry:
    """Direct connections use one-based segment and first child patch IDs.

    The second entry is -1 at the start and +1 at the end of a segment.
    """

    patches: tuple[Patch, ...]
    connections: tuple[tuple[int, int, int], ...]
    symmetry: int = 0
    cell_patches: int = 0
    suppressed: tuple[int, ...] = ()


@dataclass(frozen=True)
class _Face:
    kind: str
    first: Point
    second: Point
    third: Point | None = None
    fourth: Point | None = None
    grid: tuple[int, int] | None = None
    continuation_line: int | None = None


def _declarations(cards, *, expanded_wires=False):
    """Yield a complete face or a geometry operation in input order."""
    cards = iter(cards)
    edge = None
    has_wires = False
    for card in cards:
        code = card.code
        if code in ("GW", "GA", "GH"):
            has_wires = True
        if code in ("GM", "GR", "GX"):
            if has_wires and not expanded_wires:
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
        aspect = length * length / area if abs(_dot(u, v)) <= 1e-10 * area else None
        if not face.grid:
            yield Patch(center, t1, t2, area, aspect=aspect)
            return
        # The first SM count varies fastest. Preserve the listing's row stepping.
        start = _minus(_minus(center, u), v)
        for _ in range(rows):
            start = tuple(x + y for x, y in zip(start, v, strict=True))
            for col in range(1, columns + 1):
                p = tuple(x + col * y for x, y in zip(start, u, strict=True))
                yield Patch(p, t1, t2, area, aspect=aspect)


def _transform(card, patches, symmetry):
    """Append each generation to patches and return the new symmetry flag."""
    count = card.ints[1]
    if card.code == "GX":
        for axis in axes(count):

            def reflect(v):
                return tuple(-x if i == axis else x for i, x in enumerate(v))

            for p in patches.copy():
                if abs(p.center[axis]) <= 1e-10:
                    raise DeckError(card, "patch centre lies in the plane of symmetry")
                patches.append(
                    replace(
                        p,
                        center=reflect(p.center),
                        t1=reflect(p.t1),
                        t2=reflect(p.t2),
                        sign=-p.sign,
                    )
                )
        return 2 if count % 10 else int(bool(count))

    if card.code == "GM" and not count and symmetry:
        # With no wires the two builds can disagree on in-place MOVE symmetry.
        raise Unsupported(card, "in-place GM with active symmetry")
    rotate, position = rotation(card)
    copies = max(1, count) if card.code == "GM" else count - 1
    symmetry = 0 if card.code == "GM" else -1

    size = len(patches)
    for _ in range(copies):
        generation = [
            replace(p, center=position(p.center), t1=rotate(p.t1), t2=rotate(p.t2))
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
        yield replace(patch, center=center, area=area, aspect=1.0)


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


def _connect(patches, origins, wires, capacity, saved=None, gf=None):
    nodes = tuple(_nodes(wires))
    output = list(saved.patches) if saved else []
    connections = list(saved.patch_connections) if saved else []
    used = {segment for segment, _, _ in connections}
    suppressed = []

    def contacts(patch):
        x, y, z = patch.center
        for (a, b, c), tolerance, segment, side in nodes:
            if abs(a - x) + abs(b - y) + abs(c - z) <= tolerance:
                yield segment, side

    def subdivide(patch, card, matches):
        segment, side = matches[0]
        if not side or len(matches) > 1 or segment in used:
            raise Unsupported(card, "ambiguous wire-to-patch connection")
        if len(output) + 4 > capacity:
            raise Unsupported(card, "patch subdivision exceeds implementation limits")
        children = tuple(_children(patch))
        if any(match for child in children for match in contacts(child)):
            raise Unsupported(card, "wire contact on a subdivided patch")
        used.add(segment)
        connections.append((segment, side, len(output) + 1))
        output.extend(children)

    for patch, card in zip(patches, origins, strict=True):
        matches = list(contacts(patch))
        if not matches:
            if len(output) == capacity:
                raise Unsupported(card, "patch subdivision exceeds implementation limits")
            output.append(patch)
        else:
            subdivide(patch, card, matches)
    if saved is not None:
        # CONECT checks newly added patches first. Old patch indices are
        # permanent. SUBPH moves a joined old face to z=10000 m and appends
        # its four children after every patch submitted by the user.
        prior = {k for _, _, first in saved.patch_connections for k in range(first, first + 4)}
        count = saved.n
        for k, patch in enumerate(saved.patches, 1):
            matches = [(i, side) for i, side in contacts(patch) if i > count]
            if not matches:
                continue
            if k in prior:
                raise Unsupported(gf, "wire contact on a saved patch subdivision")
            subdivide(patch, gf, matches)
            output[k - 1] = replace(patch, center=(*patch.center[:2], 10000.0))
            suppressed.append(k)
    return tuple(output), tuple(connections), tuple(suppressed)


def build_surfaces(cards, wires, *, wire_symmetry=None, saved=None):
    """Expand geometry cards and join patches to the final, scaled wires."""
    capacity = (4096 - sum(w.n for w in wires)) // 2
    reserved = len(saved.patches) if saved else 0
    if reserved > capacity:
        raise Unsupported(cards[0], "saved patch count exceeds implementation limits")
    patches, origins = [], []
    symmetry = cell = 0
    for card, face in _declarations(cards, expanded_wires=wire_symmetry is not None):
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
                if wires and wire_symmetry is not None:
                    continue
                raise DeckError(card, "no patches to transform")
            if reserved + cell * multiplicity(card) > capacity:
                raise Unsupported(card, "patch expansion exceeds implementation limits")
            symmetry = _transform(card, patches, symmetry)
            origins.extend([card] * (len(patches) - cell))
            changed = patches
        else:
            symmetry = 0
            count = math.prod(face.grid or (1, 1))
            if reserved + len(patches) + count > capacity:
                raise Unsupported(card, "patch count exceeds implementation limits")
            changed = tuple(_expand(card, face))
            patches.extend(changed)
            origins.extend([card] * count)
        for p in changed:
            if p.area <= 0 or not all(map(math.isfinite, (*p.center, *p.t1, *p.t2, p.area))):
                raise DeckError(card, "invalid patch area or coordinates")
    if not patches and not reserved:
        return SurfaceGeometry((), ())
    if wires:
        symmetry = wire_symmetry or 0
    if saved is not None:
        symmetry = 0
    final, contacts, suppressed = _connect(
        patches, origins, wires, capacity, saved, cards[0] if saved else None
    )
    if contacts and symmetry:
        # SUBPH replaces each joined face by four children in place. Only
        # subdivisions inside the first cell increase the printed MP count.
        copies = len(patches) // cell
        for _, _, first in contacts:
            if first <= cell:
                cell += 3
        if len(final) != copies * cell:
            raise Unsupported(origins[-1], "inconsistent patch contacts across symmetry cells")
    return SurfaceGeometry(final, contacts, symmetry, cell if symmetry else len(final), suppressed)
