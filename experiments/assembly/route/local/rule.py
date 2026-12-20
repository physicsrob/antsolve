"""A fixed physical quadrature, independent of the solved current mesh."""

from math import floor

GRIDS = {"wire_axial": 1, "fine": 2, "wire_finer": 3}
SIDES = {"minus": -0.025, "plus": 0.025}
SPAN = 1.26
STARTS = (13.04, 8.0)
PROBES = (8.125, 13.775, 13.875, 13.885)


def phase(level, z):
    """Increasing-z panel fraction, signed center offset and distance to a seam."""
    length = SPAN / level
    u = (z - 1.7) / length
    u -= floor(u)
    return u, (u - 0.5) * length, min(u, 1 - u) * length


def nodes(start):
    """Cover the union of the three meshes' cuts. No probes land on seams."""
    x = [0.9491079123427585, 0.7415311855993945, 0.4058451513773972]
    w = [0.1294849661688697, 0.2797053914892766, 0.3818300505051189]
    points = [-v for v in x] + [0.0] + x[::-1]
    weights = w + [0.4179591836734694] + w[::-1]

    # Map each open seven-point Gauss rule toward the two seam locations.
    # The coarse subset weights exactly integrate cubics on the same interval.
    def offset(t):
        return t * (0.75 - 0.25 * t * t)

    outer = 1 / (24 * offset(x[1]) ** 2)
    coarse = [0.0, outer, 0.0, 1 - 2 * outer, 0.0, outer, 0.0]
    cuts = [start + d for d in (0, 0.42, 0.63, 0.84, SPAN)]
    for lo, hi in zip(cuts[:-1], cuts[1:], strict=True):
        scale = (hi - lo) / SPAN
        for t, weight, check in zip(points, weights, coarse, strict=True):
            z = (lo + hi) / 2 + (hi - lo) * offset(t)
            yield z, scale * weight * 0.75 * (1 - t * t), scale * check
