"""Real Green function moments between open sheets on disjoint round tubes."""

from ctypes import c_double, c_int
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import curved, round
from ._native import library
from ._shell import _wavenumber


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_shell_pair").shell_pair

    def buf(ndim=None):
        return np.ctypeslib.ndpointer(dtype=np.float64, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    sheet = [c_int, buf(2), c_double, c_int]
    fn.argtypes = [*sheet, *sheet, buf(1), c_double, c_int, buf(2), c_int, buf()]
    fn.restype = c_int
    return fn


def _sheet(tube, radius):
    tube = round.snapshot(tube)
    radius = round._number(radius, "sheet radius")
    if radius != tube.a:
        round.validate(replace(tube, a=radius))
    return tube.panels, curved._mesh(tube), radius, tube.m


def gram(target, source, target_radius, source_radius, offset, *, order=8, derivative=False, k=0.0):
    """Return the cross Gram of cos(kR)/(4 pi R) in metres for two separated sheets.

    Each side uses ds dphi/(2 pi), with the real Fourier modes and the
    linear mean 1-2u in panel order. The caller checks mutual clearance.
    Offset is the target translation minus the source translation.

    With derivative=True the five leading slices are the analytic slopes
    for offset x, y, z, target radius and source radius respectively,
    keeping k (rad/m), the centerlines, transported frames and cuts fixed.
    """
    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    k = _wavenumber(k)
    order = round._count(order, "shell quadrature order", 4, 20)
    shift = round._point(offset, "offset")
    x = _sheet(target, target_radius)
    y = _sheet(source, source_radius)
    shape = (x[0] * (2 * x[3] + 2), y[0] * (2 * y[3] + 2))
    out = np.zeros((5, *shape) if derivative else shape, dtype=np.float64)
    status = _kernel()(*x, *y, shift, k, order, curved._gauss(order + 2), derivative, out)
    if status == 1:
        raise MemoryError("shell pair quadrature allocation failed")
    if status == 2:
        raise ArithmeticError("shell pair separation or quadrature resolution limit")
    if status:
        raise ValueError("invalid shell pair interaction")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite shell pair interaction")
    return out
