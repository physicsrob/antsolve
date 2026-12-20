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
    """Open, nested 3/7/15-point rules on each interval between axial mesh cuts."""
    # Gauss–Kronrod nodes and weights on [-1,1]. The 7-point Gauss nodes
    # alternate with the new ones. The angular check uses three of them.
    x = [
        0.9914553711208126,
        0.9491079123427585,
        0.8648644233597691,
        0.7415311855993945,
        0.5860872354676911,
        0.4058451513773972,
        0.2077849550078985,
        0.0,
    ]
    g = [0, 0.1294849661688697, 0, 0.2797053914892766, 0, 0.3818300505051189, 0, 0.4179591836734694]
    k = [
        0.022935322010529225,
        0.06309209262997855,
        0.10479001032225018,
        0.14065325971552592,
        0.16900472663926790,
        0.19035057806478542,
        0.20443294007529889,
        0.20948214108472783,
    ]

    # Cubic map concentrates stations near the seams. For the coarse
    # three-station subset choose weights exact for cubics in physical z.
    def offset(t):
        return t * (0.75 - 0.25 * t * t)

    outer = 1 / (24 * offset(x[3]) ** 2)
    c = [0, 0, 0, outer, 0, 0, 0, 1 - 2 * outer]
    cuts = [start + d for d in (0, 0.42, 0.63, 0.84, SPAN)]
    for lo, hi in zip(cuts[:-1], cuts[1:], strict=True):
        scale = (hi - lo) / SPAN
        for j in range(-7, 8):
            i = 7 - abs(j)
            t = x[i] if j >= 0 else -x[i]
            z = (lo + hi) / 2 + (hi - lo) * offset(t)
            jac = scale * 0.75 * (1 - t * t)
            yield z, scale * c[i], jac * g[i], jac * k[i]
