"""Real Green moments between triangles and round charge sheets or annuli."""

from dataclasses import replace

import numpy as np

from . import coupling, curved, round
from ._shell import _wavenumber
from .integrals import _geometry
from .types import Surface


def gram(
    target: Surface, source: round.RoundTube, radius, offset, *, order=8, derivative=False, k=0.0
):
    """Average cos(kR)/(4 pi R) on each triangle and integrate in ds dphi/(2 pi).

    Columns follow the source panel order, with real Fourier modes then
    1-2u on each panel. Offset translates the target relative to the
    source. With derivative=True the four planes give the derivatives
    with respect to offset x, y, z and the source sheet radius in metres.
    Geometry and quadrature resolution follow mixed.mutual.
    """
    return _assemble(target, source, radius, offset, order, derivative, k, False)


def caps(target: Surface, source: round.RoundTube, b, offset, *, order=8, derivative=False, k=0.0):
    """Average cos(kR)/(4 pi R) against both annular charge distributions.

    Each triangle row has seven columns per end, start first. Integrate
    in a dt dphi/(2 pi) at r=a+(b-a)t. The trace supplies the outward
    signs. Derivative planes are offset x, y, z and outer radius b.
    """
    return _assemble(target, source, b, offset, order, derivative, k, True)


def _assemble(target, source, radius, offset, order, derivative, k, annuli):
    if not isinstance(derivative, bool):
        raise TypeError("derivative must be a boolean")
    order = round._count(order, "coupling order", 5, 16)
    k = _wavenumber(k)
    b = round._number(radius, "sheet radius")
    shift = round._point(offset, "offset")
    source = round.snapshot(source)
    if annuli and b <= source.a:
        raise ValueError("annulus outer radius must exceed the tube radius")
    if b < source.a:
        raise ValueError("sheet radius must be at least the tube radius")
    if b > source.a:
        round.validate(replace(source, a=b))
    xyz, _, _ = _geometry(target, False)
    rule = coupling._rule(order)
    shape = (len(xyz), 14 if annuli else source.panels * (2 * source.m + 2))
    out = np.zeros((4, *shape) if derivative else shape, dtype=np.float64)
    sheet = (curved._mesh(source), b, int(source.m), float(source.a) if annuli else 0.0, float(k))
    gauss = curved._gauss(order + 2)
    planes = out.reshape(-1, *shape)
    try:
        from ._kernels.mixed import charges

        charges(xyz, rule, *sheet, shift, order, gauss, derivative, planes)
    except ValueError:
        raise ValueError(
            "cannot resolve sheet and triangle interaction. Check for contact or narrow gaps"
        ) from None
    except MemoryError:
        raise MemoryError("sheet and triangle quadrature allocation failed") from None
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite sheet and triangle interaction")
    return out
