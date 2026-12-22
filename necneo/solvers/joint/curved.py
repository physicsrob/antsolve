"""Galerkin self interactions on a circular tube in free space.

The parallel transported frames and trial currents follow round.py. The kernel visits
each panel pair once, projecting its vector and charge contributions
directly into the dense impedance matrix. All dimensions are in metres.
"""

from ctypes import c_double, c_int
from functools import lru_cache

import numpy as np

from . import round
from ._native import library
from .types import ETA


def pack(tube: round.RoundTube, k):
    """Own a validated panel table and the six arrays for the two sparse lifts."""
    return _pack(round.snapshot(tube), k)


def _mesh(tube):
    return np.column_stack(
        (tube.origin, tube.tangent, tube.e1, tube.e2, tube.curvature, tube.length, tube.section)
    )


def _pack(tube, k):
    v, d = round.triplets(tube, k)
    return (_mesh(tube), *v, *d)


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.stack(((x + 1) * 0.5, w * 0.5))


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_curved").tube_matrix

    def buf(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    table = buf(np.float64, 2)
    index = buf(np.int32, 1)
    sparse = [c_int, index, index, buf(np.float64, 1)]
    fn.argtypes = [
        c_int,
        table,
        c_double,
        c_double,
        c_int,
        c_int,
        table,
        table,
        c_int,
        *sparse,
        *sparse,
        c_int,
        buf(np.complex128, 2),
    ]
    fn.restype = c_int
    return fn


def matrix(tube: round.RoundTube, k, *, order=12):
    """Return the complex symmetric PEC impedance matrix in ohms.

    k is the positive free-space wavenumber in radians per metre. Increase
    order to refine integration independently of panel or angular refinement.
    The charge lift contains 1/k, so both terms take the same overall scale.
    """
    order = round._count(order, "tube quadrature order", 4, 20)
    k = round._number(k, "wavenumber")
    tube = round.snapshot(tube)
    mesh, rv, cv, vv, rd, cd, vd = _pack(tube, k)
    n = tube.n
    out = np.zeros((n, n), dtype=np.complex128)
    status = _kernel()(
        len(mesh),
        mesh,
        tube.a,
        k,
        tube.m,
        order,
        _gauss(order),
        _gauss(order + 6),
        n,
        len(rv),
        rv,
        cv,
        vv,
        len(rd),
        rd,
        cd,
        vd,
        tube.closed,
        out,
    )
    if status == 1:
        raise MemoryError("round tube quadrature allocation failed")
    if status == 2:
        raise ArithmeticError("round tube separation or quadrature resolution limit")
    if status:
        raise ValueError("invalid round tube interaction")
    out *= 1j * ETA * k
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite round tube interaction")
    return out
