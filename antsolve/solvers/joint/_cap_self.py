"""Azimuthally uniform bound charge on one annular end of a round jacket."""

from ctypes import c_double, c_int
from functools import lru_cache
from math import ceil, log

import numpy as np

from . import curved, round
from ._native import library
from ._shell import _wavenumber


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_cap_self").cap_self
    table = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS,ALIGNED")
    fn.argtypes = [c_double, c_double, c_double, c_int, table, c_int, table]
    fn.restype = c_int
    return fn


@lru_cache(maxsize=16)
def _rule(n):
    return curved._gauss(n)


def gram(a, b, *, order=10, derivative=False, k=0.0):
    """One 7×7 self block for cos(kR)/(4πR) or its outer radius derivative.

    Integrate both shapes in a dt dφ/(2π) at radius a+(b-a)t. Neither
    measure changes with b. Keep the inner radius a and wavenumber fixed.
    """
    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    order = round._count(order, "cap quadrature order", 4, 20)
    a = round._number(a, "inner radius")
    b = round._number(b, "outer radius")
    k = _wavenumber(k)
    if b <= a:
        raise ValueError("outer radius must exceed inner radius")
    if k * b > 0.5:
        raise ValueError("cap self interaction requires k * outer_radius <= 0.5")
    # Resolve both walls in log coordinates. Beyond b/a=65 the metal
    # radius sets the smallest relative scale instead of the basis.
    width = max(log(65), log(b) - log(a)) + log(21)
    n = ceil(5 * width) + 2 * order
    if n > 320:
        raise ArithmeticError("cap radius quadrature resolution limit")
    out = np.empty((7, 7), dtype=np.float64)
    status = _kernel()(a, b, k, n, _rule(n), derivative, out)
    if status or not np.isfinite(out).all():
        raise ArithmeticError("cap self quadrature failed")
    return out
