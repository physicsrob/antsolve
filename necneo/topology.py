"""Resolve wire junctions at GE before selecting any sources or loads.

CONECT operates on existing segment ends. A geometric crossing between
ends does not create a new segment. For a closed continuation cycle the
end coordinates are replaced by their arithmetic mean in segment order.
"""

import math
from dataclasses import dataclass
from functools import reduce
from operator import add

from .cards import DeckError, Unsupported


@dataclass(frozen=True)
class _Node:
    wire: int
    index: int
    point: tuple[float, float, float]
    limits: tuple[float, ...]  # querying tolerance for each incident segment


def vertices(wire):
    """Use retained vertices, or step a new WIRE up to its supplied end."""
    v = wire.a
    yield v
    if wire._interior:
        yield from wire._interior
    elif wire.n > 1:
        step = tuple((b - a) / wire.n for a, b in zip(wire.a, wire.b, strict=True))
        for _ in range(wire.n - 1):
            v = tuple(a + d for a, d in zip(v, step, strict=True))
            yield v
    yield wire.b


def _limit(a, b):
    dx, dy, dz = (y - x for x, y in zip(a, b, strict=True))
    return 0.001 * math.sqrt(dx * dx + dy * dy + dz * dz)


def _nodes(card, wires, paths, grounded, updates):
    for wid, wire in enumerate(wires):
        points = paths[wid]
        limits = tuple(_limit(p, q) for p, q in zip(points, points[1:]))
        if not all(0 < t < math.inf for t in limits):
            raise DeckError(card, "degenerate segment after scaling")
        for index, p in enumerate(points):
            adjacent = limits[max(0, index - 1) : index + 1]
            if grounded and p[2] <= max(adjacent):
                if p[2] <= -min(adjacent):
                    raise DeckError(card, "wire below ground")
                # A uniform wire cannot touch the plane at an interior
                # node without at least one buried or in-plane segment.
                if index not in (0, wire.n) or (index == 1 and (wid, 0) in updates):
                    raise Unsupported(card, "wire in ground plane")
                updates[wid, index] = (p[0], p[1], 0.0)
                continue
            yield _Node(wid, index, p, adjacent)


def _groups(card, nodes):
    """Find unambiguous contacts under each querying segment's L1 test."""
    if len(nodes) < 2:
        return

    def extent(axis):
        values = [node.point[axis] for node in nodes]
        return max(values) - min(values)

    axis = max(range(3), key=extent)
    bound = max(max(node.limits) for node in nodes)
    ordered = sorted(range(len(nodes)), key=lambda i: nodes[i].point[axis])
    groups = {}
    for k, i in enumerate(ordered):
        a = nodes[i]
        for other in range(k + 1, len(ordered)):
            j = ordered[other]
            b = nodes[j]
            if b.point[axis] - a.point[axis] > bound:
                break
            if a.wire == b.wire:
                continue
            distance = sum(abs(x - y) for x, y in zip(a.point, b.point, strict=True))
            tolerances = a.limits + b.limits
            if distance > max(tolerances):
                continue
            if distance > min(tolerances):
                # One side alone can leave an open walk, or produce a
                # different answer depending on which wire came first.
                raise Unsupported(
                    card,
                    f"asymmetric segment connection at wire {a.wire+1} node {a.index} and wire {b.wire+1} node {b.index}",
                )
            groups.setdefault(i, {i}).add(j)
            groups.setdefault(j, {j}).add(i)
            if max(len(groups[i]), len(groups[j])) > 30:
                raise Unsupported(card, "junction exceeds the historical 30-segment limit")
    for i, group in groups.items():
        if i != min(group):
            continue
        if any(groups[j] != group for j in group):
            raise Unsupported(card, "ambiguous non-transitive segment connection")
        members = [nodes[j] for j in sorted(group)]
        if sum(len(node.limits) for node in members) > 30:
            raise Unsupported(card, "junction exceeds the historical 30-segment limit")
        yield members


def _spans(wires, paths, updates):
    """Retain a uniform span wherever possible. Preserve every segment ID."""
    cuts = [{0, w.n} for w in wires]
    for (wid, index), point in updates.items():
        cuts[wid].add(index)
        if point != paths[wid][index]:
            # Only the two neighbouring segments can change length.
            cuts[wid].update([max(0, index - 1), min(wires[wid].n, index + 1)])
            paths[wid][index] = point
    for wire, points, bounds in zip(wires, paths, cuts, strict=True):
        steps = sorted(bounds)
        if len(steps) == 2 and wire.a == points[0] and wire.b == points[-1]:
            yield wire
            continue
        for i, j in zip(steps, steps[1:]):
            yield wire._with_vertices(points[i : j + 1], generated=wire.generated or i != 0)


def connect_wires(card, wires, ge):
    """Return the explicit geometry for exact-endpoint basis construction."""
    paths = [list(vertices(wire)) for wire in wires]
    updates = {}
    nodes = list(_nodes(card, wires, paths, ge == 1, updates))
    for group in _groups(card, nodes):
        # Interior nodes enter twice, once for each connected segment end.
        values = [node.point for node in group for _ in node.limits]
        # CONECT adds each end to the running total in segment order.
        # Python 3.12+ sum() compensates rounding and can change the azimuth
        # of a vertical segment at a multi-wire junction.
        mean = tuple(reduce(add, axis) / len(values) for axis in zip(*values, strict=True))
        for node in group:
            updates[node.wire, node.index] = mean
    return list(_spans(wires, paths, updates))
