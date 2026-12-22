"""Real Green function integrals on two sheets following one circular tube."""

from ctypes import c_double, c_int
from dataclasses import replace
from functools import lru_cache

import numpy as np

from . import curved, mesh, round
from ._native import library


def _wavenumber(k):
    """Fixed free-space wavenumber in rad/m, including the static limit."""
    value = mesh.coordinates(k, name="wavenumber")
    if value.ndim or value < 0:
        raise ValueError("wavenumber must be a nonnegative scalar")
    return value.item()


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_shell").shell_gram
    table = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS,ALIGNED")
    fn.argtypes = [
        c_int,
        table,
        c_double,
        c_double,
        c_int,
        c_double,
        c_int,
        table,
        table,
        c_int,
        c_int,
        table,
    ]
    fn.restype = c_int
    return fn


def gram(tube: round.RoundTube, outer_radius, *, order=10, derivative=False, k=0.0):
    """Return the symmetric Gram matrix of cos(kR)/(4 pi R), in metres.

    Integrate in ds dphi/(2 pi) on each sheet. Order the inner sheet
    first, then the outer, each with the panel-major charge shapes from
    round.triplets (the real Fourier modes followed by 1-2u). No current
    lift or material factors enter this calculation.

    With derivative=True return its derivative with respect to outer_radius
    at fixed wavenumber k (rad/m), inner radius, centerline, frames and
    panel cuts. Both points move in an outer-outer interaction.
    """
    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    k = _wavenumber(k)
    order = round._count(order, "shell quadrature order", 4, 20)
    b = round._number(outer_radius, "outer radius")
    tube = round.snapshot(tube)
    if b <= tube.a:
        raise ValueError("outer radius must exceed tube radius")
    round.validate(replace(tube, a=b))
    n = 2 * tube.panels * (2 * tube.m + 2)
    out = np.zeros((n, n), dtype=np.float64)
    status = _kernel()(
        tube.panels,
        curved._mesh(tube),
        tube.a,
        b,
        tube.m,
        k,
        order,
        curved._gauss(order),
        curved._gauss(order + 6),
        derivative,
        tube.closed,
        out,
    )
    if status == 1:
        raise MemoryError("shell quadrature allocation failed")
    if status == 2:
        raise ArithmeticError("shell separation or quadrature resolution limit")
    if status:
        raise ValueError("invalid shell interaction")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite shell interaction")
    return out
