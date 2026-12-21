"""Interrogate numerical traces in dimensionless frequency."""

from bisect import bisect
from math import prod

XS = [i / 200 for i in range(79, 98)]
ANCHORS = [0.422578, 0.43222]
GRID = sorted(XS + ANCHORS)


def at(curve, x):
    """Four-point interpolation with the two nearest bracketing samples."""
    if x in curve:
        return curve[x]
    points = sorted(curve)
    if not points[0] <= x <= points[-1]:
        raise ValueError("refusing to extrapolate the frequency sweep")
    i = max(0, min(len(points) - 4, bisect(points, x) - 2))
    nodes = points[i : i + 4]
    return sum(curve[p] * prod((x - q) / (p - q) for q in nodes if q != p) for p in nodes)


def crossing(curve):
    """Locate the first descending B zero in the sampled band."""
    x = sorted(curve)
    for a, b in zip(x, x[1:]):
        if curve[a].imag >= 0 > curve[b].imag:
            for _ in range(38):
                m = (a + b) / 2
                if at(curve, m).imag > 0:
                    a = m
                else:
                    b = m
            return (a + b) / 2
    return None
