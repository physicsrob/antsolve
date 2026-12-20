"""Dimensionless errors for comparing the stored predictions."""

from math import hypot, isfinite


def _vector(x):
    return x if isinstance(x, tuple) else (x,)


def difference_pct(x, y, reference, floor):
    """Norm of a complex difference as a percentage of the fixed reference scale.

    In a mesh comparison, x and y are solutions on different grids while
    reference is the same fine independent prediction for both.
    """
    a, b, scale = map(_vector, (x, y, reference))
    if not len(a) == len(b) == len(scale) or not a or not 0 < floor < float("inf"):
        raise ValueError("incompatible observation or invalid scale floor")
    error = hypot(*(abs(u - v) for u, v in zip(a, b, strict=True)))
    denominator = max(hypot(*map(abs, scale)), floor)
    result = 100 * (error / denominator)
    if not isfinite(denominator) or not isfinite(result):
        raise ValueError("nonfinite comparison")
    return result
