"""Local power and PEC boundary checks for the 10 cm spacing doublet in free space."""

from math import ceil

import numpy as np


def gaussian(n, a, b):
    t, w = np.polynomial.legendre.leggauss(n)
    return (a + b) / 2 + t * ((b - a) / 2), w * ((b - a) / 2)


def plain(bounds, order):
    """Break long faces into panels of at most one metre per side."""

    def panels(a, b):
        edges = np.linspace(a, b, ceil(b - a) + 1)
        return np.hstack([gaussian(order, low, high) for low, high in zip(edges, edges[1:])])

    (x, wx), (y, wy) = [panels(*edge) for edge in bounds]
    yield np.array(np.meshgrid(x, y, indexing="ij")).reshape(2, -1).T, np.outer(wx, wy).ravel()


def pierced(bounds, center, radius, order):
    """An exterior face around one PEC crossing. No interior power flux.

    Integrate in angle and log radius to resolve the fields near the conductor.
    Each of the four sectors ends on a single edge of the rectangle.
    """
    (a, b), (c, d) = bounds
    x, y = center
    corners = np.array([(a, c), (b, c), (b, d), (a, d), (a, c)]) - center
    angles = np.unwrap(np.arctan2(corners[:, 1], corners[:, 0]))
    t, wt = gaussian(order, 0, 1)
    for k, (lower, upper) in enumerate(zip(angles, angles[1:])):
        # The edge between conductors subtends almost a half circle.
        theta, w = gaussian(2 * order if upper - lower > 2 else order, lower, upper)
        direction = np.array([np.cos(theta), np.sin(theta)])
        limit = (c - y, b - x, d - y, a - x)[k] / direction[1 - k % 2]
        span = np.log(limit / radius)
        rho = radius * np.exp(np.outer(t, span))
        points = center + (direction[:, None, :] * rho).reshape(2, -1).T
        yield points, (rho**2 * np.outer(wt, span * w)).ravel()


# Centers and half side lengths, metres. Every crossing is perpendicular.
SOURCE = {
    "half": ((0.0, 0.0, 0.0), 0.03),
    "bend": ((0.0, 0.0, 0.0), 0.04),
    "parallel_lines": ((0.0, 0.0, 0.005), 0.03),
    "doublet": ((0.0, 0.0, 1.0), 0.5),
    "yagi": ((0.2, 0.0, 0.0), 0.03),
}
JUNCTION = ((0.0, 0.0, 15.0), 0.5)


def _face(bounds, cuts, order):
    if not cuts:
        yield from plain(bounds, order)
    elif len(cuts) == 1:
        point, radius = cuts[0]
        yield from pierced(bounds, point, radius, order)
    else:
        # Two circular holes on one face. Separate them at their midplane.
        (p, r), (q, s) = cuts
        (j,) = np.flatnonzero(np.subtract(q, p))
        mid = (p[j] + q[j]) * 0.5
        for center, radius in ((p, r), (q, s)):
            rect = list(bounds)
            rect[j] = (bounds[j][0], mid) if center[j] < mid else (mid, bounds[j][1])
            yield from pierced(tuple(rect), center, radius, order)
