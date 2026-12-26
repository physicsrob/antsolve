"""Galerkin self interactions on a circular tube in free space.

The parallel transported frames and trial currents follow round.py. The kernel visits
each panel pair once, projecting its vector and charge contributions
directly into the dense impedance matrix. All dimensions are in metres.
"""

import numpy as np

from . import round
from .types import ETA


def _mesh(tube):
    return np.column_stack(
        (tube.origin, tube.tangent, tube.e1, tube.e2, tube.curvature, tube.length, tube.section)
    )


def _pack(tube, k):
    """Panel table and the six sparse lift arrays of a round.snapshot tube."""
    v, d = round.triplets(tube, k)
    return (_mesh(tube), *v, *d)


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.stack(((x + 1) * 0.5, w * 0.5))


def matrix(tube: round.RoundTube, k, *, order=12):
    """Return the complex symmetric PEC impedance matrix in ohms.

    k is the positive free-space wavenumber in radians per metre. Increase
    order to refine integration independently of panel or angular refinement.
    The charge lift contains 1/k, so both terms take the same overall scale.
    """
    from ._kernels.swept import tube_matrix

    order = round._count(order, "tube quadrature order", 4, 20)
    k = round._number(k, "wavenumber")
    tube = round.snapshot(tube)
    if not (tube.a > 0 and k > 0):
        raise ValueError("invalid round tube interaction")
    mesh, rv, cv, vv, rd, cd, vd = _pack(tube, k)
    try:
        out = tube_matrix(
            np.ascontiguousarray(mesh, dtype=np.float64),
            float(tube.a),
            float(k),
            int(tube.m),
            _gauss(order),
            _gauss(order + 6),
            int(tube.n),
            rv,
            cv,
            vv,
            rd,
            cd,
            vd,
            bool(tube.closed),
        )
    except ValueError as error:
        raise ArithmeticError("round tube separation or quadrature resolution limit") from error
    out *= 1j * ETA * k
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite round tube interaction")
    return out
