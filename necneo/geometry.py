"""Render the segment topology used by the solver, without reconnecting wires."""

from itertools import pairwise
from math import asin, atan2, sqrt

from .kernels import links
from .kernels.profile import NEC2
from .topology import vertices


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
        for start, stop in pairwise(vertices(wire)):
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
