"""Moments between both open annular ends and one circular side sheet."""

from ctypes import c_double, c_int
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import curved, round
from ._native import library
from ._shell import _wavenumber


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_cap_side").cap_side

    def buf(ndim=None):
        return np.ctypeslib.ndpointer(dtype=np.float64, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    fn.argtypes = [
        c_int,
        buf(2),
        c_double,
        c_double,
        c_int,
        buf(2),
        c_double,
        c_int,
        buf(1),
        c_double,
        c_int,
        buf(2),
        c_int,
        c_int,
        c_int,
        buf(),
    ]
    fn.restype = c_int
    return fn


def gram(target, source, b, s, offset, *, order=8, derivative=False, k=0.0, local=False, end=None):
    """Integrate cos(kR)/(4 pi R) over target annuli and a source side.

    Rows give the seven charge profiles at the start and then at the
    end, with measure a dt dphi/(2 pi). Columns use the panel-major
    charge shapes with measure ds dphi/(2 pi). Offset translates the
    target relative to the source. The caller checks mutual clearance.

    For separate tubes derivative=True returns five matrices, one each
    for offset x, y, z, cap outer radius b and side radius s. For local
    interactions on one tube, return the single total b derivative,
    moving the side as well when s=b. A fixed side may be on or
    inside the inner rim, including a conductor behind an air layer.
    For a local block set end=0 or end=1 to return only the seven rows
    for the first or last cut plane respectively.
    """
    if not isinstance(local, bool) or not isinstance(derivative, bool):
        raise TypeError("local and derivative must be booleans")
    order = round._count(order, "cap quadrature order", 4, 20)
    k = _wavenumber(k)
    b = round._number(b, "outer radius")
    s = round._number(s, "side radius")
    shift = round._point(offset, "offset")
    if local and (target is not source or shift.any()):
        raise ValueError("local cap interactions require the same tube at zero offset")
    t = round.snapshot(target)
    if b <= t.a:
        raise ValueError("outer radius must exceed tube radius")
    round.validate(replace(t, a=b))
    if local:
        if s > t.a and s != b:
            raise ValueError("local side radius must be at most the inner radius or equal b")
        y = t
    else:
        y = round.snapshot(source)
        if s != y.a:
            round.validate(replace(y, a=s))
    if end is not None and not local:
        raise ValueError("selecting a single end requires a local cap interaction")
    which = -1 if end is None else round._count(end, "end", 0, 1)
    shape = (14 if end is None else 7, y.panels * (2 * y.m + 2))
    out = np.zeros((5, *shape) if derivative and not local else shape, dtype=np.float64)
    mesh = curved._mesh(t)
    status = _kernel()(
        t.panels,
        mesh,
        t.a,
        b,
        y.panels,
        mesh if local else curved._mesh(y),
        s,
        y.m,
        shift,
        k,
        order,
        curved._gauss(order + 4),
        local,
        derivative,
        which,
        out,
    )
    if status == 1:
        raise MemoryError("cap and side quadrature allocation failed")
    if status == 2:
        raise ArithmeticError("cap and side separation or quadrature resolution limit")
    if status:
        raise ValueError("invalid cap and side interaction")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite cap and side interaction")
    return out
