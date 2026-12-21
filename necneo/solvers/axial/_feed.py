"""Work-paired excitation on the positive half of an axial dipole."""

from math import pi

import numpy as np
import torch

from ..joint.types import ETA
from ._types import Section


# Integrals of the equispaced Lagrange basis over the unit interval.
_WEIGHTS = {
    1: (1 / 2, 1 / 2),
    2: (1 / 6, 4 / 6, 1 / 6),
    3: (1 / 8, 3 / 8, 3 / 8, 1 / 8),
    4: (7 / 90, 32 / 90, 12 / 90, 32 / 90, 7 / 90),
}


def source(section: Section, k: float, r: np.ndarray, z: np.ndarray, degree: int) -> np.ndarray:
    """Raw load before identifying traces, in the original rectangular grid.

    A voltage span drives the exterior minus interior trace of an open
    tube at 1 V peak. A physical gap drives 1 A uniformly through the disk
    of radius b. Integrating the volume current against the radial test
    derivative leaves a trace at b since the test vanishes on the axis.
    """
    g, b = section.span, section.source_radius
    stop = int(np.searchsorted(z, g / 2))
    if (
        degree not in _WEIGHTS
        or not 0 < stop < len(z)
        or z[stop] != g / 2
        or z[0] != 0
        or stop % degree
    ):
        raise ValueError("the half span must cover complete axial elements starting at zero")
    length = np.diff(z[: stop + 1 : degree])
    weight = np.zeros(stop + 1)
    for i, coefficient in enumerate(_WEIGHTS[degree]):
        weight[i : i + stop : degree] += coefficient * length
    rhs = np.zeros((len(r), len(z)), dtype=np.complex128)
    if b is None:
        inside = int(np.searchsorted(r, section.radius))
        if inside + 1 >= len(r) or r[inside] != section.radius or r[inside + 1] != section.radius:
            raise ValueError("a voltage span needs both traces at the metal radius")
        rhs[inside + 1, : stop + 1] = (2j * pi * k / ETA / g) * weight
        rhs[inside, : stop + 1] = -rhs[inside + 1, : stop + 1]
    else:
        row = int(np.searchsorted(r, b))
        if not 0 < b <= section.radius or row >= len(r) or r[row] != b:
            raise ValueError("the source radius must be a radial station within the disk")
        # For b equal to the wire radius, choose the inner copy before folding.
        rhs[row, : stop + 1] = 2 * weight / b**2
    if not np.isfinite(rhs).all():
        raise ValueError("unresolved axial source scale")
    return rhs


def normalize(section: Section, k: float, field: torch.Tensor, rhs: torch.Tensor):
    """Return Q = 2 pi r H_phi and terminal current, both for 1 V peak.

    The reaction uses an ordinary transpose. Both raw arguments include
    the original inside and outside traces on the full half-section grid.
    """
    factor = 2j * pi * k / ETA
    if section.source_radius is None:
        return field, (2 / factor) * torch.sum(rhs * field)

    # For 1 A, V = 2(g/b² - DᵀQ)/factor. Since sum(D) = g/b², subtract
    # pointwise before reduction. Omitting the direct source work here
    # would discard the field of the impressed current itself.
    voltage = (2 / factor) * torch.sum(rhs * (1 - field))
    if not torch.isfinite(voltage) or voltage == 0:
        raise ArithmeticError("unresolved physical gap voltage")
    current = voltage.reciprocal()
    return field * current, current
