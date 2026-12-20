"""Disjoint mutual reactions with a swept circular source."""

from ctypes import c_double, c_int
from functools import lru_cache

import numpy as np

from . import coupling, curved, round
from ._native import library
from .integrals import _geometry
from .types import ETA, Surface


@lru_cache(maxsize=2)
def _kernel(faces):
    lib = library("_mixed")
    fn = lib.faces if faces else lib.mutual

    def buf(dtype, ndim=None):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    table = buf(np.float64, 2)
    sparse = [c_int, buf(np.int32, 1), buf(np.int32, 1), buf(np.float64, 1)]
    tube = [c_int, table, c_int, c_double, c_int, *sparse, *sparse]
    sheet = [c_int, buf(np.float64, 3), buf(np.int32, 2), c_int, c_int, table, c_int]
    fn.argtypes = [
        *(sheet if faces else tube),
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
    """Return tested -E or [-E, -ETA H] due to the electric source current.

    offset is the target shift minus the source shift in metres. The
    result is in ohms. The analytic derivative in ohms per metre has
    shape (3, rows, columns) in x,y,z order. For reverse excitation use
    transpose on electric rows and negative transpose on magnetic rows.
    Disjoint straight parallel panels use a one-dimensional integral of
    angular moments. General panels use adaptive axial quadrature.
    """
    if not isinstance(dielectric, bool) or not isinstance(derivative, bool):
        raise TypeError("dielectric and derivative must be booleans")
    if not isinstance(source, round.RoundTube):
        raise TypeError("expected a round tube source")
    order = round._count(order, "coupling order", 5, 16)
    k = round._number(k, "free-space wavenumber")
    shift = round._point(offset, "offset")
    y = _tube(source, k)
    faces = isinstance(target, Surface)
    if faces:
        xyz, labels, nt = _geometry(target, dielectric)
        rule = coupling._rule(order)
        x = (len(xyz), xyz, labels, nt, len(rule), rule, dielectric)
    else:
        if not isinstance(target, round.RoundTube):
            raise TypeError("expected a round tube or triangulated target")
        if dielectric:
            raise ValueError("a round tube cannot be a dielectric target")
        x = _tube(target, k)
        nt = x[2]
    # Use the sizes going into the native call even if another thread
    # mutates a caller-owned array while its snapshot is being taken.
    shape = (2 * nt if dielectric else nt, y[2])
    out = np.zeros((3, *shape) if derivative else shape, dtype=np.complex128)
    n = order + 2
    status = _kernel(faces)(*x, *y, k, shift, order, n, curved._gauss(n), derivative, out)
    if status == 1:
        raise ValueError(
            "cannot resolve this round tube interaction. Check for contact, "
            "narrow gaps or electrically large panels"
        )
    if status == 2:
        raise MemoryError("round tube coupling quadrature allocation failed")
    if status:
        raise RuntimeError("round tube mutual assembly failed")
    out[..., :nt, :] *= 1j * ETA * k
    if dielectric:
        out[..., nt:, :] *= ETA
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite mutual interaction")
    return out
