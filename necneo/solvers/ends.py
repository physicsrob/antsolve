"""Resolve the rim of an open wire without moving a port or a report station."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, pairwise

from .problem import Sampling, Wires

# Four geometrically spaced knots inside the terminal element. Keep their
# fractions fixed through geometry changes, frequency sweeps and derivatives.
_RIM = tuple(Fraction(1, 4**j) for j in (4, 3, 2, 1))


def graded(wires, sampling, plane, contacts):
    """Subdivide only the outermost child at a free end of the conductor."""
    degree = Counter(i for pair in wires.ends for i in pair)
    joins = {(segment, side) for segment, side, _ in contacts}
    offsets = tuple(accumulate(sampling.counts, initial=0))
    ends = {}
    for (start, stop), (a, b) in zip(pairwise(offsets), wires.ends, strict=True):
        for i, node, side in ((start, a, -1), (stop - 1, b, 1)):
            if degree[node] != 1 or (i + 1, side) in joins:
                continue
            if plane and wires.points_m[node][2].detach().item() == 0:
                continue
            knots = ends.setdefault(i, set())
            for f in _RIM:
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
    return Sampling(sampling.counts, tuple(parts), widths)


def for_model(model, parts):
    """Reconstruct the internal cuts from a saved physical model."""
    base = Sampling(tuple(w.n for w in model.wires), parts)
    return graded(Wires.from_model(model), base, model.ge == 1, model.patch_connections)
