"""Real Green function integrals on two sheets following one circular tube."""

from dataclasses import replace

import numpy as np

from . import curved, mesh, round


def _wavenumber(k):
    """Fixed free-space wavenumber in rad/m, including the static limit."""
    value = mesh.coordinates(k, name="wavenumber")
    if value.ndim or value < 0:
        raise ValueError("wavenumber must be a nonnegative scalar")
    return value.item()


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
    from ._kernels.swept import shell_gram

    try:
        out = shell_gram(
            np.ascontiguousarray(curved._mesh(tube), dtype=np.float64),
            float(tube.a),
            float(b),
            int(tube.m),
            float(k),
            curved._gauss(order),
            curved._gauss(order + 6),
            derivative,
            bool(tube.closed),
        )
    except ValueError as error:
        raise ArithmeticError("shell separation or quadrature resolution limit") from error
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite shell interaction")
    return out
