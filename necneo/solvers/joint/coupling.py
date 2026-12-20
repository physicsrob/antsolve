"""Reciprocal reactions of separated conductors and dielectric surfaces in air."""

from ctypes import c_double, c_int
from functools import lru_cache
from math import pi
from numbers import Integral, Real

import numpy as np

from ._native import library
from .integrals import _geometry, smooth_rule
from .types import ETA, Surface


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_coupling").mutual

    def buf(dtype, ndim=None):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    body = [c_int, buf(np.float64, 3), buf(np.int32, 2), c_int]
    fn.argtypes = [
        *body,
        *body,
        c_double,
        buf(np.float64, 1),
        c_int,
        buf(np.float64, 2),
        c_int,
        c_int,
        c_int,
        buf(np.complex128),
    ]
    fn.restype = c_int
    return fn


def _rule(order):
    if not isinstance(order, Integral) or not 5 <= order <= 16:
        raise ValueError("coupling order must be an integer from 5 to 16")
    if order <= 6:
        return smooth_rule(order)
    # Higher orders use a collapsed square. The area factor costs one
    # degree of exactness, so n points integrate through degree 2*n - 2.
    x, w = np.polynomial.legendre.leggauss(int(order) - 2)
    a, b = np.meshgrid((x + 1) / 2, (x + 1) / 2, indexing="ij")
    return np.stack(
        (a, b * (1 - a), (1 - a) * (1 - b), np.outer(w, w) * (1 - a) / 2), axis=2
    ).reshape(-1, 4)


def mutual(
    target: Surface,
    source: Surface,
    k,
    offset,
    *,
    dielectric=False,
    source_dielectric=False,
    derivative=False,
    order=6,
):
    """Return the left-hand block for a pair of separated surfaces in air.

    A solid target (dielectric=True) tests [-E, -ETA H]. A solid source
    (source_dielectric=True) provides [J, M/ETA]. Conductors take just the
    electric rows or columns. The reverse block is the transpose with a
    sign change on both mixed electric/magnetic blocks, without conjugation.
    Material properties enter the self blocks only.

    offset is the target shift minus the source shift in metres. Its
    derivative has shape (3, rows, columns) in x, y, z order, in ohms per
    metre. Reversing the offset gives an additional derivative minus sign.

    Use only with disjoint surfaces. Local integration bisects the larger
    panel as needed for distance or electrical size. Orders 5 and 6 use
    symmetric cubature. Higher orders use a collapsed square with order
    minus two Gauss nodes per axis. The analytic derivative uses the same
    nodes as the forward solve at the given offset. Changing offset can
    change the integration partition, so verify sensitive slopes at a
    higher order and against a fresh solve.
    """
    if not all(isinstance(x, bool) for x in (dielectric, source_dielectric, derivative)):
        raise TypeError("dielectric, source_dielectric and derivative must be booleans")
    if not isinstance(k, Real) or isinstance(k, bool) or not np.isfinite(k) or k <= 0:
        raise ValueError("expected a fixed positive free-space wavenumber")
    if getattr(offset, "requires_grad", False):
        raise ValueError("use gradients.mutual for a live translation")
    shift = np.asarray(offset)
    if shift.shape != (3,) or shift.dtype.kind not in "iuf" or not np.isfinite(shift).all():
        raise ValueError("expected a finite real offset of shape (3,)")
    shift = np.require(shift, dtype=np.float64, requirements=["C", "A"])
    rule = _rule(order)
    xt, mt, nt = _geometry(target, dielectric)
    xs, ms, ns = _geometry(source, source_dielectric)
    shape = (2 * nt if dielectric else nt, 2 * ns if source_dielectric else ns)
    out = np.zeros((3, *shape) if derivative else shape, dtype=np.complex128)
    status = _kernel()(
        len(xt),
        xt,
        mt,
        nt,
        len(xs),
        xs,
        ms,
        ns,
        k,
        shift,
        len(rule),
        rule,
        dielectric,
        source_dielectric,
        derivative,
        out,
    )
    if status == 1:
        raise ValueError(
            "cannot resolve this surface pair. Check for contact and refine triangles "
            "near narrow gaps or at high frequency"
        )
    if status == 2:
        raise MemoryError("coupling quadrature allocation failed")
    if status:
        raise RuntimeError("mutual surface assembly failed")
    out *= ETA / (4 * pi)
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite mutual interaction")
    return out
