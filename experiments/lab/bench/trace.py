"""Affine chart coordinates and a conservative reading range for a scanned trace."""

from dataclasses import dataclass
from math import hypot


@dataclass(frozen=True)
class Axes:
    # Pixel coordinates increase rightward and downward. The ends of each
    # calibrated axis also specify their physical value in radians or mS.
    origin: tuple
    horizontal: tuple
    vertical: tuple

    def units(self, dc, dr):
        cx, cy = self.origin
        ax, ay, x = self.horizontal
        bx, by, y = self.vertical
        ux, uy = (ax - cx) / x, (ay - cy) / x
        vx, vy = (bx - cx) / y, (by - cy) / y
        det = ux * vy - vx * uy
        return (dc * vy - dr * vx) / det, (ux * dr - uy * dc) / det

    def coordinates(self, point):
        return self.units(point[0] - self.origin[0], point[1] - self.origin[1])

    def tolerance(self, pixels):
        # Convert independent tolerances on both pixel coordinates.
        a, b = self.units(pixels, 0)
        c, d = self.units(0, pixels)
        return abs(a) + abs(c), abs(b) + abs(d)


@dataclass(frozen=True)
class Reading:
    center: float
    low: float
    high: float


def sample(points, x):
    for (a, y1), (b, y2) in zip(points, points[1:]):
        if a <= x <= b:
            return y1 + (x - a) * (y2 - y1) / (b - a)
    raise ValueError("measurement is not bracketed")


def trace(axes, pixels, station, radius):
    """Propagate a reading tolerance over the full local piecewise linear trace."""
    points = [axes.coordinates(p) for p in pixels]
    if any(q[0] <= p[0] for p, q in zip(points, points[1:])):
        raise ValueError("trace must advance in electrical length")
    dx, dy = axes.tolerance(radius)
    lo, hi = station - dx, station + dx
    values = [sample(points, lo), sample(points, hi)]
    values.extend(y for x, y in points if lo < x < hi)
    return Reading(sample(points, station), min(values) - dy, max(values) + dy)


def bound(g, b, yc):
    """Upper bound on reflection movement over a rectangle of admittances."""
    dg = max(g.high - g.center, g.center - g.low)
    db = max(b.high - b.center, b.center - b.low)
    a = complex(g.center, b.center)
    # Distance from -Yc to the nearest point in the rectangle.
    minimum = hypot(max(g.low + yc, -yc - g.high, 0), max(b.low, -b.high, 0))
    if minimum == 0:
        raise ValueError("rectangle includes the reflection pole")
    return 2 * yc * hypot(dg, db) / (abs(yc + a) * minimum)
