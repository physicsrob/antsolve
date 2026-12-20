"""Disjoint mutual reactions with a swept circular source."""

from ctypes import c_double, c_int
from functools import lru_cache

import numpy as np

from . import curved, round
from ._native import library
from .types import ETA, Surface


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_mixed").mutual

    def buf(dtype, ndim=None):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    table = buf(np.float64, 2)
    sparse = [c_int, buf(np.int32, 1), buf(np.int32, 1), buf(np.float64, 1)]
    tube = [c_int, table, c_int, c_double, c_int, *sparse, *sparse]
    fn.argtypes = [
        *tube,
        *tube,
        c_double,
        buf(np.float64, 1),
        c_int,
        c_int,
        table,
        c_int,
        buf(np.complex128),
    ]
    fn.restype = c_int
    return fn


def _tube(tube, k):
    mesh, rv, cv, vv, rd, cd, vd = curved.pack(tube, k)
    return len(mesh), mesh, tube.n, tube.a, tube.m, len(rv), rv, cv, vv, len(rd), rd, cd, vd


def mutual(
    target: round.RoundTube | Surface,
    source: round.RoundTube,
    k,
    offset,
    *,
    dielectric=False,
    derivative=False,
    order=6,
):
    """Return tested -E due to the electric source current in ohms.

    offset is the target shift minus the source shift in metres. The
    analytic derivative has shape (3, rows, columns) in x,y,z order.
    Disjoint straight parallel panels use a one-dimensional integral of
    angular moments. General panels use adaptive axial quadrature.
    """
    if not isinstance(dielectric, bool) or not isinstance(derivative, bool):
        raise TypeError("dielectric and derivative must be booleans")
    if not isinstance(source, round.RoundTube) or not isinstance(target, round.RoundTube):
        raise TypeError("expected a round tube pair")
    if dielectric:
        raise ValueError("a round tube cannot be a dielectric target")
    order = round._count(order, "coupling order", 5, 16)
    k = round._number(k, "free-space wavenumber")
    shift = round._point(offset, "offset")
    x, y = _tube(target, k), _tube(source, k)
    shape = (target.n, source.n)
    out = np.zeros((3, *shape) if derivative else shape, dtype=np.complex128)
    n = order + 2
    status = _kernel()(*x, *y, k, shift, order, n, curved._gauss(n), derivative, out)
    if status == 1:
        raise ValueError(
            "cannot resolve this round tube interaction. Check for contact, "
            "narrow gaps or electrically large panels"
        )
    if status == 2:
        raise MemoryError("round tube coupling quadrature allocation failed")
    if status:
        raise RuntimeError("round tube mutual assembly failed")
    out *= 1j * ETA * k
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite mutual interaction")
    return out
