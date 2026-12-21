"""Direct Coulomb moments between triangles and one circular charge sheet."""

from ctypes import c_double, c_int
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import coupling, curved, round
from ._native import library
from .integrals import _geometry
from .types import Surface


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_mixed").shell_face_gram

    def buf(ndim=None):
        return np.ctypeslib.ndpointer(
            dtype=np.float64, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED"
        )

    table = buf(2)
    fn.argtypes = [
        c_int,
        buf(3),
        c_int,
        table,
        c_int,
        table,
        c_double,
        c_int,
        buf(1),
        c_int,
        c_int,
        table,
        c_int,
        buf(),
    ]
    fn.restype = c_int
    return fn


def gram(
    target: Surface,
    source: round.RoundTube,
    radius,
    offset,
    *,
    order=8,
    derivative=False,
):
    """Average 1/(4 pi R) on each target triangle and integrate in ds dphi/(2 pi).

    Columns follow the source panel order, with real Fourier modes then
    1-2u on each panel. Offset translates the target relative to the
    source. With derivative=True the four planes give the derivatives
    with respect to offset x, y, z and the source sheet radius in metres.
    Geometry and quadrature resolution follow mixed.mutual.
    """
    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    order = round._count(order, "coupling order", 5, 16)
    b = round._number(radius, "sheet radius")
    shift = round._point(offset, "offset")
    source = round.snapshot(source)
    if b < source.a:
        raise ValueError("sheet radius must be at least the tube radius")
    if b > source.a:
        round.validate(replace(source, a=b))
    xyz, _, _ = _geometry(target, False)
    rule = coupling._rule(order)
    shape = (len(xyz), source.panels * (2 * source.m + 2))
    out = np.zeros((4, *shape) if derivative else shape, dtype=np.float64)
    n = order + 2
    status = _kernel()(
        len(xyz),
        xyz,
        len(rule),
        rule,
        source.panels,
        curved._mesh(source),
        b,
        source.m,
        shift,
        order,
        n,
        curved._gauss(n),
        derivative,
        out,
    )
    if status == 1:
        raise ValueError(
            "cannot resolve sheet and triangle interaction. Check for contact or narrow gaps"
        )
    if status == 2:
        raise MemoryError("sheet and triangle quadrature allocation failed")
    if status:
        raise RuntimeError("sheet and triangle assembly failed")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite sheet and triangle interaction")
    return out
