"""Pointwise necessary tests for moving a measured pair through one fixture."""

from math import hypot, isfinite
from itertools import product


def distance(a, b):
    """Smith-chart pseudohyperbolic distance from two passive admittances."""
    if not (isfinite(abs(a)) and isfinite(abs(b)) and min(a.real, b.real) > 0):
        raise ValueError("expected two finite admittances with positive conductance")
    return abs(a - b) / abs(a + b.conjugate())


def bounds(a, b, allowance, second=None):
    """Exact extrema when every component can move by ±allowance.

    For fixed conductances, D grows with the absolute susceptance difference.
    On an edge where g is fixed, the only possible interior minimum occurs
    at the other conductance sqrt(g² + dB²). The only stationary points
    inside the rectangle have dB = 0 and equal conductances. In this case
    an edge also attains zero. The maximum is attained at a corner.
    """
    distance(a, b)
    sa = allowance
    sb = sa if second is None else second
    if not (0 <= sa < a.real and 0 <= sb < b.real):
        raise ValueError("allowances must leave positive conductance")
    ga = (a.real - sa, a.real + sa)
    gb = (b.real - sb, b.real + sb)
    delta = abs(a.imag - b.imag)
    low = max(0.0, delta - sa - sb)
    high = delta + sa + sb

    def edge(g, other):
        h = max(other[0], min(other[1], hypot(g, low)))
        return distance(g, h + 1j * low)

    d_min = min(*(edge(g, gb) for g in ga), *(edge(g, ga) for g in gb))
    d_max = max(distance(g, h + 1j * high) for g, h in product(ga, gb))
    return d_min, d_max


def can_delay(meas, model, allowance):
    """Could an ideal matched line of any length explain one reading? Units mS."""
    lo, hi = bounds(meas, 20.0, allowance, second=0)
    return lo <= distance(model, 20.0) <= hi


def required(compatible, limit):
    """Infimum common component allowance for a monotone feasibility test.

    Report no finite answer if compatibility needs a nonpositive lower
    conductance bound. No phase or component value is returned.
    """
    if compatible(0.0):
        return 0.0
    low, high = 0.0, limit * (1 - 1e-12)
    if not compatible(high):
        return None
    for _ in range(48):
        m = (low + high) / 2
        if compatible(m):
            high = m
        else:
            low = m
    return high
