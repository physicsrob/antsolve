"""Static checks of historical storage, tags and connection walks.

The reserve consists of authenticated input data, never arbitrary decks.
No simulation code is imported. Only segment endpoints, patch centers and
sizes needed for the array and connectivity checks are retained.
"""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from itertools import pairwise
import math

from .reserve_cards import Inapplicable

RAD = 0.01745329252
MAX_STORAGE = 5000  # larger of the two DATAGN array lengths


@dataclass(frozen=True)
class Dimensions:
    tags: tuple[int, ...]
    patches: int
    max_junction: int
    max_basis: int

    @property
    def segments(self):
        return len(self.tags)

    def locate(self, tag, ordinal):
        if ordinal <= 0:
            raise Inapplicable("nonpositive segment ordinal")
        for index, value in enumerate(self.tags, 1):
            if not tag or tag == value:
                ordinal -= 1
                if not ordinal:
                    return index
        raise Inapplicable("segment address outside expanded structure")


def _capacity(segments, patches):
    if segments + patches > MAX_STORAGE or min(segments, patches) < 0:
        raise Inapplicable("DATAGN geometry exceeds maximum native capacity")


def _wire(card):
    tag, count = card.ints
    f = tuple(map(float, card.reals))
    if tag < 0 or count <= 0:
        raise Inapplicable("invalid segment count or tag")
    if card.code == "GW":
        if f[6] <= 0 or f[:3] == f[3:6]:
            raise Inapplicable("nonpositive or tapered wire requires additional review")
        step = tuple((f[i + 3] - f[i]) / count for i in range(3))
        p = f[:3]
        yield p
        for _ in range(1, count):
            p = tuple(x + dx for x, dx in zip(p, step, strict=True))
            yield p
        yield f[3:6]
    elif card.code == "GA":
        radius, start, end, wire = f[:4]
        if min(radius, wire) <= 0 or not 0 < abs(end - start) < 360.00001:
            raise Inapplicable("invalid ARC dimensions")
        angle = start * RAD
        for _ in range(count + 1):
            yield (radius * math.cos(angle), 0.0, radius * math.sin(angle))
            angle += (end - start) * RAD / count
    else:
        spacing, length, a, b, c, d, wire = f
        if not spacing or not length or min(a, c, wire) <= 0 or min(b, d) < 0:
            raise Inapplicable("invalid HELIX dimensions")
        z = 0.0
        for _ in range(count + 1):
            angle = z * 6.2831852 / spacing
            x = (a + (c - a) * z / abs(length)) * math.cos(angle)
            ry = (b or a) if a == c else b + ((d or c) - b) * z / abs(length)
            y = ry * math.sin(angle)
            yield (x, y, z) if length > 0 else (y, x, z)
            z += abs(length / count)


def _patches(card, cards):
    f = tuple(map(float, card.reals))
    if card.code == "SP":
        if card.ints != (0, 0) or f[5] <= 0:
            raise Inapplicable("unreviewed SP patch construction")
        yield (f[:3], f[5])
        return
    m, n = card.ints
    nxt = next(cards, None)
    if min(m, n) < 1 or nxt is None or nxt.code != "SC":
        raise Inapplicable("SM needs dimensions and a continuation")
    _capacity(0, m * n)
    first, second, last = f[:3], f[3:6], tuple(map(float, nxt.reals[:3]))
    u = [(second[i] - first[i]) / m for i in range(3)]
    v = [(last[i] - second[i]) / n for i in range(3)]
    area = math.hypot(*(u[i - 1] * v[i] - v[i - 1] * u[i] for i in range(3)))
    if not area:
        raise Inapplicable("degenerate surface cells")
    for j in range(n):
        for i in range(m):
            yield (tuple(first[k] + (i + 0.5) * u[k] + (j + 0.5) * v[k] for k in range(3)), area)


def _move(f):
    # Rotate successively around X, Y, Z, then translate.
    def transform(point):
        p = list(point)
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            c, s = math.cos(f[i] * RAD), math.sin(f[i] * RAD)
            p[j], p[k] = c * p[j] - s * p[k], s * p[j] + c * p[k]
        return tuple(p[i] + f[i + 3] for i in range(3))

    return transform


def _transform(card, segments, patches, fixed):
    increment, count = card.ints
    f = tuple(map(float, card.reals))
    if count < 0 or card.code == "GR" and not count:
        raise Inapplicable("invalid transformation count")
    start = 0
    if card.code == "GM":
        wanted = int(f[6] + 0.5)
        if wanted:
            start = next((i for i, (t, _, _) in enumerate(segments) if t == wanted), None)
            if start is None:
                raise Inapplicable("starting tag for MOVE is absent")
        transform = _move(f)
        copies = count
    elif card.code == "GR":
        angle = 6.283185308 / count
        s, c = math.sin(angle), math.cos(angle)

        def transform(p):
            x, y, z = p
            return x * c - y * s, y * c + x * s, z

        copies = count - 1
    else:
        # Every selected GX axis doubles all geometry, with Z first.
        if not 0 < count <= 999:
            raise Inapplicable("invalid reflection mask")
        for axis in (2, 1, 0):
            if count // (10 ** (2 - axis)) % 10:
                _capacity(2 * len(segments), 2 * len(patches))

                def mirror(point):
                    return tuple(-v if i == axis else v for i, v in enumerate(point))

                for tag, a, b in segments[:]:
                    if abs(a[axis]) + abs(b[axis]) <= 1e-5 or a[axis] * b[axis] < -1e-6:
                        raise Inapplicable("wire in or crossing REFLC plane")
                    segments.append((tag + increment if tag else tag, mirror(a), mirror(b)))
                patches.extend((mirror(p), area) for p, area in patches[:])
                increment *= 2
        return
    if not segments and not patches:
        raise Inapplicable("transformation of empty geometry")
    _capacity(len(segments) + copies * (len(segments) - start), len(patches) * (1 + copies))
    group, faces = segments[start:], patches[:]
    for _ in range(copies or int(card.code == "GM")):
        group = [
            (
                tag + increment if tag or (fixed and card.code == "GM") else tag,
                transform(a),
                transform(b),
            )
            for tag, a, b in group
        ]
        faces = [(transform(p), area) for p, area in faces]
        if copies:
            segments.extend(group)
            patches.extend(faces)
        else:
            segments[start:], patches[:] = group, faces


def _expand(cards, fixed):
    segments, patches = [], []
    cards = iter(cards)
    for c in cards:
        i, j = c.ints
        if c.code in ("GW", "GA", "GH"):
            _capacity(len(segments) + j, len(patches))
            segments.extend((i, a, b) for a, b in pairwise(_wire(c)))
        elif c.code in ("SM", "SP"):
            _capacity(len(segments), len(patches) + (i * j if c.code == "SM" else 1))
            patches.extend(_patches(c, cards))
        elif c.code == "GS":
            k = float(c.reals[0])
            if k <= 0:
                raise Inapplicable("invalid scale")

            def scale(p):
                return tuple(k * x for x in p)

            segments = [(t, scale(a), scale(b)) for t, a, b in segments]
            patches = [(scale(p), area * k * k) for p, area in patches]
        elif c.code in ("GX", "GM", "GR"):
            if c.code == "GR" and j > 16:
                raise Inapplicable("SSX exceeds 16 symmetry sections")
            _transform(c, segments, patches, fixed)
        else:
            raise Inapplicable("unreviewed geometry operation")
    if not segments and not patches:
        raise Inapplicable("empty structure")
    if any(abs(tag) > 2147483647 for tag, _, _ in segments):
        raise Inapplicable("transformed integer tag overflow")
    return segments, patches


def _l1(a, b):
    return abs(a[0] - b[0]) + abs(a[1] - b[1]) + abs(a[2] - b[2])


def _junctions(segments, patches, grounded):
    """Trace each circular connection list under the native endpoint search.

    A missing return path can leave a non-terminating walk in SBF. The
    per-segment arrays in TBF count neighbors from *both* segment ends.
    """
    points, limits, ground = [], [], set()
    for _, a, b in segments:
        tol = 0.001 * math.dist(a, b)
        if not 0 < tol < math.inf:
            raise Inapplicable("degenerate segment")
        if grounded and min(a[2], b[2]) <= -tol:
            raise Inapplicable("wire below GE ground plane")
        if grounded and max(a[2], b[2]) <= tol:
            raise Inapplicable("wire in GE ground plane")
        for p in (a, b):
            if grounded and p[2] <= tol:
                ground.add(len(points))
                p = (p[0], p[1], 0.0)
            points.append(p)
            limits.append(tol)
    # Search only endpoints within the longest coordinate's interval.
    axis = max(
        range(3),
        key=lambda k: max((p[k] for p in points), default=0)
        - min((p[k] for p in points), default=0),
    )
    order = sorted(range(len(points)), key=lambda idx: points[idx][axis])
    xs = [points[idx][axis] for idx in order]
    starts = [None] * len(points)
    for idx, (p, tol) in enumerate(zip(points, limits, strict=True)):
        if idx in ground:
            starts[idx] = idx
            continue
        lo, hi = bisect_left(xs, p[axis] - tol), bisect_right(xs, p[axis] + tol)
        near = (j for j in order[lo:hi] if j // 2 != idx // 2 and _l1(p, points[j]) <= tol)
        starts[idx] = min(
            near, key=lambda j: ((j // 2 - idx // 2) % len(segments), j % 2), default=None
        )
    count = len(patches)
    for center, area in patches:
        if not 0 < area < math.inf or not all(map(math.isfinite, center)):
            raise Inapplicable("degenerate patch")
        nearby = []
        for idx, p in enumerate(points):
            limit = 0.001 * _l1(p, points[idx ^ 1])
            if _l1(p, center) <= limit:
                nearby.append(idx)
        if nearby:
            if len(nearby) != 1 or starts[nearby[0]] is not None:
                raise Inapplicable("branched patch contact requires a separate safety review")
            # SUBPH places the four new centers sqrt(area/8) from their
            # parent. Bound possible repeated subdivisions before allocation.
            offset = math.sqrt(area / 8)
            if any(
                abs(math.dist(p, center) - offset) <= 0.001 * _l1(p, points[k ^ 1])
                for k, p in enumerate(points)
            ):
                raise Inapplicable("possible repeated SUBPH subdivision")
            u = nearby[0]
            starts[u] = u
            count += 3
    _capacity(len(segments), count)
    degrees = []
    for idx, node in enumerate(starts):
        if node is None:
            degrees.append(0)
        elif node == idx:
            degrees.append(1)
        else:
            cycle = {idx}
            while node not in cycle:
                if node is None or len(cycle) >= 30:
                    raise Inapplicable("open or excessive CONECT junction")
                cycle.add(node)
                node = starts[node]
            if node != idx or len({j // 2 for j in cycle}) != len(cycle):
                raise Inapplicable("ambiguous CONECT walk")
            degrees.append(len(cycle) - 1)
    entries = max((1 + a + b for a, b in zip(degrees[::2], degrees[1::2], strict=True)), default=0)
    if entries > 30:
        raise Inapplicable("TBF exceeds 30 entries across two segment ends")
    return count, max(degrees, default=0) + int(bool(degrees)), entries


def dimensions(cards, profile, ge):
    """Obtain storage and tag information without invoking a solver."""
    try:
        segments, patches = _expand(cards, profile == "fixed")
        count, degree, entries = _junctions(segments, patches, ge > 0)
    except ArithmeticError as exc:
        raise Inapplicable("geometry arithmetic out of range") from exc
    return Dimensions(tuple(t for t, _, _ in segments), count, degree, entries)
