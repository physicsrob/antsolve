"""TE and TM transforms of the physical electric trial currents over a plane.

A column is the integrated current vector per ampere, projected onto a
polarization. With peak exp(+j omega t) fields, the downward source phase
is exp(+j k (u d.r - mu z)), including the rigid displacement. For
mu = -j x the height factor is exp(-k x z). No conjugation is applied.
"""

from functools import lru_cache
from weakref import WeakKeyDictionary

import numpy as np

from . import curved, round
from ._spectrum import _tube_bounds
from .integrals import _geometry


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
# private snapshot before reuse and pass only its tables to the kernel,
# which runs without the GIL.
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
    from ._kernels.ground_modes import sheet_modes, tube_modes

    if isinstance(body, round.RoundTube):
        _, tube, minimum, mesh, row, col, values = _tube_data(body, k)
        low = minimum + shift[2]
        modes = tube_modes
        args = (mesh, low, float(tube.a), int(tube.m), row, col, values, _rule(order))
        n = tube.n
    else:
        xyz, labels, n = _geometry(body, False)
        low = xyz[:, :, 2].min(axis=1) + shift[2]
        modes = sheet_modes
        args = (xyz, labels)
    if not np.isfinite(low).all() or ((waves[:, 1] < 0).any() and low.min() <= 0):
        raise ValueError("evanescent modes require a body wholly above the plane")
    try:
        out = modes(*args, int(n), k, shift, waves)
    except ArithmeticError:
        raise ArithmeticError("cannot resolve the ground spectrum on this conductor") from None
    except ValueError:
        raise ValueError("invalid ground mode geometry") from None
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite ground mode transform")
    return out
