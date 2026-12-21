"""Can one fixed passive two-port take the computed loads to both chart readings?"""

from itertools import combinations
import json
from math import atanh, hypot, tanh

from .check import (
    HERE,
    NUMERICAL,
    PHYSICAL,
    PROBES,
    STATIONS,
    TOLERANCE,
    compare,
    number,
    predictions,
    reflection,
)
from .trace import Axes, trace


def distance(a, b):
    """Pseudohyperbolic separation of two complex reflection coefficients."""
    if not (abs(a) < 1 and abs(b) < 1):
        raise ValueError("positive real part required")
    return abs((a - b) / (1 - a.conjugate() * b))


def closest(one, two):
    """Minimum separation of points in two impedance or admittance rectangles."""
    a, b = one
    c, d = two
    if min(a.low, c.low) <= 0:
        raise ValueError("rectangle touches the imaginary axis")
    gap = max(0, b.low - d.high, d.low - b.high)
    # With x fixed, minimize (x^2+y^2+gap^2)/xy over the other
    # coordinate. Except at zero gap, an optimum lies on an edge.
    candidates = []
    for left, right in ((a, c), (c, a)):
        for x in (left.low, left.high):
            y = max(right.low, min(right.high, hypot(x, gap)))
            candidates.append(hypot(x - y, gap) / hypot(x + y, gap))
    return min(candidates)


def gap_at_error(a, b, limit, error):
    """Clearance between a's error disk and all admissible first readings.

    The second reading lies in a Euclidean disk around b strictly inside
    the unit disk. Expand that disk by the allowed hyperbolic separation.
    The first disk only enters the final ordinary distance check.
    """
    s = abs(b)
    if not (0 <= limit < 1 and 0 <= error < 1 - s):
        raise ValueError("invalid separation or second reading disk")
    lo, hi = atanh(s - error), atanh(s + error)
    center = tanh((hi + lo) / 2) * b / s if s else 0j
    r = tanh((hi - lo) / 2 + atanh(limit))
    norm = 1 - r * r * abs(center) ** 2
    c = center * (1 - r * r) / norm
    radius = r * (1 - abs(center) ** 2) / norm
    return abs(a - c) - error - radius


def necessary_error(a, b, limit):
    """Smallest common error satisfying the two-point condition."""
    if distance(a, b) <= limit:
        return 0.0
    if abs(a) < abs(b):
        a, b = b, a
    low, high = 0.0, (1 - abs(b)) * 0.99
    if gap_at_error(a, b, limit, high) > 0:
        raise ValueError("expand the search beyond the disk formula")
    for _ in range(48):
        mid = (low + high) / 2
        if gap_at_error(a, b, limit, mid) > 0:
            low = mid
        else:
            high = mid
    return low


def comparisons():
    rows = predictions()
    fig1 = compare(rows, json.loads((HERE / "trace.json").read_text()))
    fig2 = json.loads((HERE / "figure2.json").read_text())
    axes = Axes(**fig2["axes"])
    measures = {}
    trials = {}
    for row in fig1:
        station = row["station"]
        rx = tuple(trace(axes, fig2[name], station, fig2["reading_px"]) for name in ("R", "X"))
        via_z = reflection(1000 / complex(rx[0].center, rx[1].center))
        measures[station] = (((row["G"], row["B"]), reflection(row["observed"])), (rx, via_z))
        trials[station] = [
            rows[station, tag]["gamma"] for tag in ("nominal", *NUMERICAL, *PHYSICAL)
        ]
        trials[station].extend(number(rows[station, "nominal"], tag) for tag in PROBES)
    for i, j in combinations(STATIONS, 2):
        limit = max(distance(x, y) for x, y in zip(trials[i], trials[j]))
        for figure, ((box_a, a), (box_b, b)) in enumerate(zip(measures[i], measures[j]), 1):
            yield i, j, figure, limit, closest(box_a, box_b), necessary_error(a, b, limit)


def main():
    print("beta*h pair   figure  max model   min reading   error floor for centres")
    common = set()
    floor = {}
    for i, j, fig, limit, minimum, error in comparisons():
        print(f"{i:.1f} {j:.1f}         {fig}     {limit:.6f}    {minimum:.6f}      {error:.6f}")
        if minimum > limit + 1e-8:
            common.add((i, j, fig))
        floor[fig] = max(error, floor.get(fig, 0))
    if not all((1.0, x, fig) in common for x in (2.0, 2.5) for fig in (1, 2)):
        raise ArithmeticError("revisit consistency across the two plots")
    if not (floor[2] < TOLERANCE < floor[1]):
        raise ArithmeticError("revisit sensitivity of engineering decision to plot")


if __name__ == "__main__":
    main()
