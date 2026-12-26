"""Real Green function moments between open sheets on disjoint round tubes."""

from dataclasses import replace

import numpy as np

from . import curved, round
from ._shell import _wavenumber


def _sheet(tube, radius):
    tube = round.snapshot(tube)
    radius = round._number(radius, "sheet radius")
    if radius != tube.a:
        round.validate(replace(tube, a=radius))
    return curved._mesh(tube), float(radius), int(tube.m)


def gram(target, source, target_radius, source_radius, offset, *, order=8, derivative=False, k=0.0):
    """Return the cross Gram of cos(kR)/(4 pi R) in metres for two separated sheets.

    Each side uses ds dphi/(2 pi), with the real Fourier modes and the
    linear mean 1-2u in panel order. The caller checks mutual clearance.
    Offset is the target translation minus the source translation.

    With derivative=True the five leading slices are the analytic slopes
    for offset x, y, z, target radius and source radius respectively,
    keeping k (rad/m), the centerlines, transported frames and cuts fixed.
    """
    from ._kernels.tube_pair import MAX_ORDER, sheets

    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    k = _wavenumber(k)
    order = round._count(order, "shell quadrature order", 4, 20)
    shift = round._point(offset, "offset")
    x = _sheet(target, target_radius)
    y = _sheet(source, source_radius)
    if not (len(x[0]) and len(y[0]) and max(x[2], y[2]) <= MAX_ORDER):
        raise ValueError("invalid shell pair interaction")
    shape = (len(x[0]) * (2 * x[2] + 2), len(y[0]) * (2 * y[2] + 2))
    out = np.zeros((5 if derivative else 1, *shape), dtype=np.float64)
    try:
        sheets(*x, *y, shift, float(k), int(order), curved._gauss(order + 2), out)
    except ValueError:
        # Every argument was validated above, leaving only resolution limits.
        raise ArithmeticError("shell pair separation or quadrature resolution limit") from None
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite shell pair interaction")
    return out if derivative else out[0]
