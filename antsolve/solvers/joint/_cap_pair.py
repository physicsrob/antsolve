"""Charge on two distinct annular end faces of jacketed tubes."""

from dataclasses import replace

import numpy as np

from . import curved, round
from ._shell import _wavenumber


def _ends(tube, radius):
    tube = round.snapshot(tube)
    if radius <= tube.a:
        raise ValueError("cap outer radius must exceed tube radius")
    round.validate(replace(tube, a=radius))
    return curved._mesh(tube)[[0, -1]], tube.a, radius


def gram(target, source, b, s, offset, *, order=8, derivative=False, k=0.0, local=False):
    """Integrate cos(kR)/(4 pi R) with measure a dt dphi/(2 pi) on each cap.

    The caller checks the two jackets for clearance. Both matrices use seven
    shapes per end, start then end. With derivative=True the five 14 by 14
    slices differentiate target-minus-source offset and outer radii b, s.

    local=True returns only the 7 by 7 start versus end block on one tube.
    Its derivative moves both outer rims together at fixed metal radius.
    """
    if not isinstance(derivative, bool) or not isinstance(local, bool):
        raise TypeError("derivative and local must be booleans")
    order = round._count(order, "cap quadrature order", 4, 20)
    shift = round._point(offset, "offset")
    b = round._number(b, "target outer radius")
    s = round._number(s, "source outer radius")
    k = _wavenumber(k)
    if local and (target is not source or s != b or shift.any()):
        raise ValueError("local cap pair requires one tube, equal radii and zero offset")
    x = _ends(target, b)
    y = x if target is source and b == s else _ends(source, s)
    from ._kernels.cap_pair import cap_pair

    radial = curved._gauss(order + 12)
    angular = curved._gauss(order + 4)
    try:
        out = cap_pair(*x, *y, shift, k, order, radial, angular, derivative, local)
    except ValueError as error:
        message = "cap pair separation or quadrature resolution limit"
        raise ArithmeticError(message) from error
    if not np.isfinite(out).all():
        raise ValueError("invalid cap pair interaction")
    return out if derivative and not local else out[0]
