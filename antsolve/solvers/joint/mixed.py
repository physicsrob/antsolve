"""Disjoint mutual reactions with a swept circular source."""

import numpy as np

from . import coupling, curved, round
from .integrals import _geometry
from .types import ETA, Surface


def _tube(tube, k):
    tube = round.snapshot(tube)
    mesh, *lifts = curved._pack(tube, k)
    return mesh, int(tube.n), float(tube.a), int(tube.m), *lifts


def mutual(
    target: round.RoundTube | Surface,
    source: round.RoundTube,
    k,
    offset,
    *,
    dielectric=False,
    derivative=False,
    order=6,
):
    """Return tested -E or [-E, -ETA H] due to the electric source current.

    offset is the target shift minus the source shift in metres. The
    result is in ohms. The analytic derivative in ohms per metre has
    shape (3, rows, columns) in x,y,z order. For reverse excitation use
    transpose on electric rows and negative transpose on magnetic rows.
    Disjoint straight parallel panels use a one-dimensional integral of
    angular moments. General panels use adaptive axial quadrature.
    """
    if not isinstance(dielectric, bool) or not isinstance(derivative, bool):
        raise TypeError("dielectric and derivative must be booleans")
    if not isinstance(source, round.RoundTube):
        raise TypeError("expected a round tube source")
    order = round._count(order, "coupling order", 5, 16)
    k = round._number(k, "free-space wavenumber")
    shift = round._point(offset, "offset")
    y = _tube(source, k)
    faces = isinstance(target, Surface)
    if faces:
        xyz, labels, nt = _geometry(target, dielectric)
        rule = coupling._rule(order)
    else:
        if not isinstance(target, round.RoundTube):
            raise TypeError("expected a round tube or triangulated target")
        if dielectric:
            raise ValueError("a round tube cannot be a dielectric target")
        x = _tube(target, k)
        nt = x[1]
    # Use the sizes going into the kernel even if another thread
    # mutates a caller-owned array while its snapshot is being taken.
    shape = (2 * nt if dielectric else nt, y[1])
    out = np.zeros((3, *shape) if derivative else shape, dtype=np.complex128)
    planes = out.reshape(-1, *shape)
    gauss = curved._gauss(order + 2)
    try:
        if faces:
            from ._kernels.mixed import faces as kernel

            kernel(xyz, labels, rule, dielectric, y, k, shift, order, gauss, derivative, planes)
        else:
            from ._kernels.tube_pair import mutual as kernel

            kernel(x, y, k, shift, order, gauss, derivative, planes)
    except ValueError:
        raise ValueError(
            "cannot resolve this round tube interaction. Check for contact, "
            "narrow gaps or electrically large panels"
        ) from None
    except MemoryError:
        raise MemoryError("round tube coupling quadrature allocation failed") from None
    out[..., :nt, :] *= 1j * ETA * k
    if dielectric:
        out[..., nt:, :] *= ETA
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite mutual interaction")
    return out
