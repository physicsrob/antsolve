"""Resolve open rims and corners without moving a port or a report station."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, pairwise

from ..kernels.domain import corner_joints
from .problem import Sampling, Wires

# Four geometrically spaced knots inside the terminal element. Keep their
# fractions fixed through geometry changes, frequency sweeps and derivatives.
_RIM = tuple(Fraction(1, 4**j) for j in (4, 3, 2, 1))
_CORNER = tuple(Fraction(1, 2**j) for j in (5, 4, 3, 2, 1))


def graded(wires, sampling, plane, contacts):
    """Add local knots inside the adjacent child of each affected leg."""
    corners = sampling.corner_joints
    if corners is None:
        coords = tuple(tuple(d.item() for d in p.detach().unbind()) for p in wires.points_m)
        corners = corner_joints(coords, wires.ends, plane=plane)
    corners = set(corners)
    degree = Counter(i for pair in wires.ends for i in pair)
    joins = {(segment, side) for segment, side, _ in contacts}
    offsets = tuple(accumulate(sampling.counts, initial=0))
    ends = {}
    for (start, stop), (a, b) in zip(pairwise(offsets), wires.ends, strict=True):
        for i, node, side in ((start, a, -1), (stop - 1, b, 1)):
            if (i + 1, side) in joins:
                continue
            if node in corners:
                fractions = _CORNER
            elif degree[node] == 1 and not (plane and wires.points_m[node][2].detach().item() == 0):
                fractions = _RIM
            else:
                continue
            knots = ends.setdefault(i, set())
            for f in fractions:
                u = f / sampling.parts[i]
                knots.add(u if side < 0 else 1 - u)
    if not ends:
        return sampling
    parts = list(sampling.parts)
    widths = {}
    for i, knots in ends.items():
        n = parts[i]
        knots.update(Fraction(j, n) for j in range(n + 1))
        widths[i] = tuple(b - a for a, b in pairwise(sorted(knots)))
        parts[i] = len(widths[i])
    return Sampling(sampling.counts, tuple(parts), widths, tuple(sorted(corners)))


def for_model(model, parts):
    """Reconstruct the internal cuts from a saved physical model."""
    base = Sampling(tuple(w.n for w in model.wires), parts)
    return graded(Wires.from_model(model), base, model.ge == 1, model.patch_connections)
