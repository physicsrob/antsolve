"""TE and TM transforms of the physical electric trial currents over a plane.

A column is the integrated current vector per ampere, projected onto a
polarization. With peak exp(+j omega t) fields, the downward source phase
is exp(+j k (u d.r - mu z)), including the rigid displacement. For
mu = -j x the height factor is exp(-k x z). No conjugation is applied.
"""

from ctypes import c_double, c_int
from functools import lru_cache
from weakref import WeakKeyDictionary

import numpy as np

from . import curved, round
from ._native import library
from ._spectrum import _tube_bounds
from .integrals import _geometry


@lru_cache(maxsize=1)
def _kernel():
    native = library("_ground_modes")

    def array(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    real, table = array(np.float64, 1), array(np.float64, 2)
    index = array(np.int32, 1)
    common = [c_int, c_double, real, c_int, table, array(np.complex128, 3)]
    tube = native.tube_modes
    tube.argtypes = [
        c_int,
        table,
        real,
        c_double,
        c_int,
        c_int,
        index,
        index,
        real,
        c_int,
        table,
        *common,
    ]
    sheet = native.sheet_modes
    sheet.argtypes = [c_int, array(np.float64, 3), array(np.int32, 2), *common]
    tube.restype = sheet.restype = c_int
    return tube, sheet


@lru_cache(maxsize=19)
def _rule(order):
    return curved._gauss(order + 2)


def _directions(batch):
    mu, u, d = map(np.asarray, (batch.mu, batch.u, batch.d))
    if (
        mu.ndim != 1
        or not 0 < len(mu) < 2**31
        or u.shape != mu.shape
        or d.shape != (len(mu), 2)
        or mu.dtype.kind not in "fiuc"
        or u.dtype.kind not in "fiu"
        or d.dtype.kind not in "fiu"
    ):
        raise ValueError("expected one vertical and one horizontal wave vector per mode")
    waves = np.ascontiguousarray(np.column_stack((mu.real, mu.imag, u, d)), dtype=np.float64)
    c, y, u, dx, dy = waves.T
    if (
        not np.isfinite(waves).all()
        or np.any((abs(c) > 1) | (y > 0) | ((y != 0) & (c != 0)) | (u < 0))
        or not np.allclose(np.hypot(dx, dy), 1, atol=2e-12, rtol=0)
        or not np.allclose(np.hypot(c, u), np.hypot(1, y), atol=0, rtol=2e-12)
    ):
        raise ValueError("expected propagating or downward decaying modes in air")
    return waves


# Every spectral ring uses the same sparse lifts and local height bounds.
# A weak key lets one prepared body expire as soon as its caller releases
# it. Even a read-only view may alias mutable storage. Compare against the
# private snapshot before reuse and pass only its tables to native code.
_tubes = WeakKeyDictionary()


def _tube_data(body, k):
    entry = _tubes.get(body)
    if entry is not None:
        round._storage(body)
        prior_k, fixed, *_ = entry
        if (
            prior_k == k
            and fixed.a == body.a
            and fixed.m == body.m
            and all(
                np.array_equal(getattr(fixed, name), getattr(body, name))
                for name in (
                    "origin",
                    "tangent",
                    "e1",
                    "e2",
                    "curvature",
                    "length",
                    "section",
                    "joint",
                )
            )
        ):
            return entry
    fixed = round.snapshot(body)
    mesh, row, col, values, *_ = curved._pack(fixed, k)
    low = _tube_bounds(fixed)[0][:, 2].copy()
    entry = (k, fixed, low, mesh, row, col, values)
    _tubes[body] = entry
    return entry


def transform(body, k, shift, batch, order):
    """Downward transforms B^- with shape (directions, 2, electric unknowns).

    The transverse directions are s = zhat cross d and p^- = -mu*d-u*zhat.
    On the propagating axis pass a negative real mu for the upward transform.
    Inputs are fixed geometry, a positive wavenumber in rad/m, and a Cartesian
    displacement in metres. The caller integrates over modes and handles
    differentiation of the rigid translation phase.
    """
    k = round._number(k, "wavenumber")
    shift = round._point(shift, "shift")
    order = round._count(order, "ground quadrature order", 6, 24)
    waves = _directions(batch)
    if isinstance(body, round.RoundTube):
        _, tube, minimum, mesh, row, col, values = _tube_data(body, k)
        low = minimum + shift[2]
        args = (
            tube.panels,
            mesh,
            low,
            tube.a,
            tube.m,
            len(row),
            row,
            col,
            values,
            order + 2,
            _rule(order),
        )
        n = tube.n
        index = 0
    else:
        xyz, labels, n = _geometry(body, False)
        low = xyz[:, :, 2].min(axis=1) + shift[2]
        args = (len(xyz), xyz, labels)
        index = 1
    if not np.isfinite(low).all() or ((waves[:, 1] < 0).any() and low.min() <= 0):
        raise ValueError("evanescent modes require a body wholly above the plane")
    out = np.zeros((len(waves), 2, n), dtype=np.complex128)
    status = _kernel()[index](*args, n, k, shift, len(waves), waves, out)
    if status == 1:
        raise MemoryError("ground mode allocation failed")
    if status == 2:
        raise ArithmeticError("cannot resolve the ground spectrum on this conductor")
    if status:
        raise ValueError("invalid ground mode geometry")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite ground mode transform")
    return out
