"""Check continuous wire spans after GE has decided the deck's connectivity."""

import warnings

import numpy as np

from ..cards import Unsupported
from .accuracy import AccuracyWarning


def _candidates(start, stop, tolerance):
    """Bound temporary storage even if every pair of boxes intersects."""
    low = np.minimum(start, stop) - tolerance[:, None]
    high = np.maximum(start, stop) + tolerance[:, None]
    ids = np.arange(len(start))
    rows = max(1, 65536 // len(start))
    for k in range(0, len(start), rows):
        block = slice(k, k + rows)
        mask = ids[block, None] < ids
        for axis in range(3):
            mask &= low[block, axis, None] <= high[:, axis]
            mask &= high[block, axis, None] >= low[:, axis]
        a, b = mask.nonzero()
        if len(a):
            yield a + k, b


def _dot(a, b):
    return (a * b).sum(axis=1)


def _where(p):
    return "(" + ", ".join(format(x, ".9g") for x in p) + ") m"


def _overlap(start, stop, unit, length, i, j, tolerance):
    """Both endpoints of the shorter span must lie on the longer span's axis."""
    swap = length[i] < length[j]
    a, b = np.where(swap, j, i), np.where(swap, i, j)
    u = unit[a]
    first = start[b] - start[a]
    last = stop[b] - start[a]
    t, s = _dot(first, u), _dot(last, u)
    low = np.maximum(0, np.minimum(t, s))
    high = np.minimum(length[a], np.maximum(t, s))
    overlap = high - low > tolerance
    overlap &= np.linalg.norm(first - t[:, None] * u, axis=1) <= tolerance
    overlap &= np.linalg.norm(last - s[:, None] * u, axis=1) <= tolerance
    if overlap.any():
        k = overlap.argmax()
        left = start[a[k]] + low[k] * u[k]
        right = start[a[k]] + high[k] * u[k]
        return (
            f"Resolved wire spans {i[k]+1} and {j[k]+1} duplicate the same conductor "
            f"between {_where(left)} and {_where(right)}. Check for repeated or overlapping wires."
        )


def _crossing(start, stop, unit, length, i, j, tolerance):
    """Check where nonparallel axes meet inside a span with no common GE node."""
    a, b, c, d = start[i], stop[i], start[j], stop[j]
    shared = (a == c).all(1) | (a == d).all(1) | (b == c).all(1) | (b == d).all(1)
    u, v = unit[i], unit[j]
    normal = np.cross(u, v)
    square = _dot(normal, normal)
    keep = ~shared & (square > np.finfo(float).eps ** 2)
    if not keep.any():
        return None
    delta = (c - a)[keep]
    i, j, u, v = i[keep], j[keep], u[keep], v[keep]
    n = normal[keep] / square[keep, None]
    s = _dot(np.cross(delta, v), n).clip(0, length[i])
    # Project onto the other axis instead of dividing by the small
    # squared sine twice. Near parallelism the two independently solved
    # coordinates can disagree along the axis by much more than the gap.
    t = _dot(s[:, None] * u - delta, v).clip(0, length[j])
    right = delta + t[:, None] * v
    s = _dot(right, u).clip(0, length[i])
    left = s[:, None] * u
    tolerance = tolerance[keep]
    interior = ((t > tolerance) & (t < length[j] - tolerance)) | (
        (s > tolerance) & (s < length[i] - tolerance)
    )
    met = interior & (np.linalg.norm(left - right, axis=1) <= tolerance)
    if met.any():
        k = met.argmax()
        return (
            f"Resolved wire spans {i[k]+1} and {j[k]+1} meet near {_where(start[i[k]]+left[k])} "
            "without a shared segment end. They remain unconnected there. To make a joint, "
            "split the wires there or align their segment ends."
        )


def check(wires, trigger):
    """Report one unresolved intersection per job. Reject any repeated metal."""
    if len(wires) < 2:
        return
    start = np.array([w.a for w in wires], dtype=float)
    stop = np.array([w.b for w in wires], dtype=float)
    radius = np.array([w.radius for w in wires])
    length = np.linalg.norm(stop - start, axis=1)
    unit = (stop - start) / length[:, None]
    # GE walks the original coordinates when splitting a span. Account for
    # rounding there as well as in the local projections. Cap the tolerance
    # at a tiny fraction of the radius for large coordinate offsets.
    eps = np.finfo(float).eps
    scale = np.maximum(abs(start), abs(stop)).max(axis=1)
    roundoff = 32 * eps * np.maximum(scale, length)
    near = np.maximum(32 * eps * length, np.sqrt(eps) * radius)
    warning = None
    for i, j in _candidates(start, stop, near):
        # The advisory can also catch small residuals from deck rotations.
        tolerance = np.minimum(near[i], near[j])
        limit = np.minimum(np.maximum(roundoff[i], roundoff[j]), tolerance)
        overlap = _overlap(start, stop, unit, length, i, j, limit)
        if overlap:
            warnings.warn(overlap, AccuracyWarning, stacklevel=4)
            raise Unsupported(trigger, overlap)
        if warning is None:
            warning = _crossing(start, stop, unit, length, i, j, tolerance)
    if warning:
        warnings.warn(warning, AccuracyWarning, stacklevel=4)
