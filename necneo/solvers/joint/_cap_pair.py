"""Charge on two distinct annular end faces of jacketed tubes."""

from ctypes import c_double, c_int
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import curved, round
from ._native import library
from ._shell import _wavenumber


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_cap_pair").cap_pair

    def buf(ndim=None):
        return np.ctypeslib.ndpointer(dtype=np.float64, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    ends = [buf(2), c_double, c_double]
    fn.argtypes = [*ends, *ends, buf(1), c_double, c_int, buf(2), buf(2), c_int, c_int, buf()]
    fn.restype = c_int
    return fn


def _ends(tube, radius):
    tube = round.snapshot(tube)
    if radius <= tube.a:
        raise ValueError("cap outer radius must exceed tube radius")
    round.validate(replace(tube, a=radius))
    return curved._mesh(tube)[[0, -1]], tube.a, radius


def gram(target, source, b, s, offset, *, order=8, derivative=False, k=0.0, local=False):
    """Integrate cos(kR)/(4 pi R) with measure a dt dphi/(2 pi) on each cap.

    The caller checks the two jackets for clearance. Both matrices use seven
    shapes per end, start then end. With derivative=True the five 14 by 14
    slices differentiate target-minus-source offset and outer radii b, s.

    local=True returns only the 7 by 7 start versus end block on one tube.
    Its derivative moves both outer rims together at fixed metal radius.
    """
    if not isinstance(derivative, bool) or not isinstance(local, bool):
        raise TypeError("derivative and local must be booleans")
    order = round._count(order, "cap quadrature order", 4, 20)
    shift = round._point(offset, "offset")
    b = round._number(b, "target outer radius")
    s = round._number(s, "source outer radius")
    k = _wavenumber(k)
    if local and (target is not source or s != b or shift.any()):
        raise ValueError("local cap pair requires one tube, equal radii and zero offset")
    x = _ends(target, b)
    y = x if target is source and b == s else _ends(source, s)
    shape = (7, 7) if local else (5, 14, 14) if derivative else (14, 14)
    out = np.zeros(shape, dtype=np.float64)
    status = _kernel()(
        *x,
        *y,
        shift,
        k,
        order,
        curved._gauss(order + 12),
        curved._gauss(order + 4),
        derivative,
        local,
        out,
    )
    if status == 1:
        raise MemoryError("cap pair quadrature allocation failed")
    if status == 2:
        raise ArithmeticError("cap pair separation or quadrature resolution limit")
    if status or not np.isfinite(out).all():
        raise ValueError("invalid cap pair interaction")
    return out
