"""Find the rising reactance zero and verify it with actual field solutions."""

from math import isfinite, prod

HEIGHTS = (74, 109, 151, 192, 243, 295, 346, 398, 499, 601, 702, 803)
SOLVERS = ("nec2", "opennec", "modern")
LIGHT = 299800.0  # MHz mm
MAX_X = 0.005  # equivalent dipole ohms
MAX_STEP = 0.0002  # relative distance to a bracketing solve


class Unresolved(ValueError):
    """No single resolved series resonance in the search interval."""


def design_mhz(height):
    return 0.225 * LIGHT / height


def sweep(height, level):
    return [k / 100 * LIGHT / height for k in range(20, 27, 1 if level == 1 else 3)]


def bracket(points):
    """Require just one increasing change of sign, allowing an exact zero."""
    keys = sorted(points)
    neg = [x for x in keys if points[x] < 0]
    pos = [x for x in keys if points[x] > 0]
    if not neg or not pos:
        raise Unresolved("missing_bracket")
    a, b = neg[-1], pos[0]
    if a >= b or any(not (a < x < b) for x in keys if points[x] == 0):
        raise Unresolved("multiple_crossings")
    if len(keys) - len(neg) - len(pos) > 1:
        raise Unresolved("zero_plateau")
    return a, b


def propose(points, a, b):
    """Prefer inverse quadratic interpolation through the two ends and one neighbor."""
    other = [x for x in points if points[x] not in (points[a], points[b])]
    if other:
        nodes = a, b, min(other, key=lambda x: abs(points[x]))
        c = sum(
            x * prod(points[y] / (points[y] - points[x]) for y in nodes if y != x)
            for x in nodes
        )
        if a < round(c, 6) < b:
            return c
    c = a - points[a] * (b - a) / (points[b] - points[a])
    return c if a < round(c, 6) < b else (a + b) / 2


def crossing(evaluate, initial):
    """The return value is always an evaluated coordinate, in MHz or in mm."""
    points = {}

    def add(x):
        x = round(x, 6)
        if x in points:
            raise Unresolved("stalled")
        value = evaluate(x)
        if not isfinite(value):
            raise ValueError("nonfinite reactance")
        points[x] = value

    for x in initial:
        add(x)
    for _ in range(15):
        a, b = bracket(points)
        best = min(points, key=lambda x: abs(points[x]))
        if abs(points[best]) <= MAX_X:
            # If the evaluated zero lands exactly at X = 0, verify both sides.
            if points[best] >= 0 and best - a > MAX_STEP * best:
                add(best * (1 - 0.9 * MAX_STEP))
            elif points[best] <= 0 and b - best > MAX_STEP * best:
                add(best * (1 + 0.9 * MAX_STEP))
            else:
                return best
        else:
            add(propose(points, a, b))
    raise Unresolved("no_convergence")
