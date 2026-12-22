"""Work-paired excitation on the positive half of an axial dipole."""

from math import isfinite, log, pi

import numpy as np
import torch

from .._conventions import ETA
from ._types import Section


# Integrals of the equispaced Lagrange basis over the unit interval.
_WEIGHTS = {
    1: (1 / 2, 1 / 2),
    2: (1 / 6, 4 / 6, 1 / 6),
    3: (1 / 8, 3 / 8, 3 / 8, 1 / 8),
    4: (7 / 90, 32 / 90, 12 / 90, 32 / 90, 7 / 90),
}
_FLOAT = np.finfo(np.float64)
_VOLTAGE_TOLERANCE = 1e-3


def _factor(k):
    value = 2j * pi * float(k) / ETA
    if not _FLOAT.tiny <= value.imag < np.inf:
        raise ValueError("unresolved axial frequency scale")
    return value


def source(section: Section, k: float, r: np.ndarray, z: np.ndarray, degree: int) -> np.ndarray:
    """Raw load before identifying traces, in the original rectangular grid.

    A voltage span drives the exterior minus interior trace of an open
    tube at 1 V peak. A physical gap drives 1 A uniformly through the disk
    of radius b. Integrating the volume current against the radial test
    derivative leaves a trace at b since the test vanishes on the axis.
    """
    g, b = section.span, section.source_radius
    factor = _factor(k)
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
        row = inside + 1
        with np.errstate(over="ignore", under="ignore", invalid="ignore"):
            rhs[row, : stop + 1] = (factor / g) * weight
        rhs[inside, : stop + 1] = -rhs[inside + 1, : stop + 1]
    else:
        row = int(np.searchsorted(r, b))
        if not 0 < b <= section.radius or row >= len(r) or r[row] != b:
            raise ValueError("the source radius must be a radial station within the disk")
        # For b equal to the wire radius, choose the inner copy before folding.
        area = float(b) * float(b)
        if not _FLOAT.tiny <= area < np.inf:
            raise ValueError("unresolved source radius on the end disk")
        with np.errstate(over="ignore", under="ignore"):
            rhs[row, : stop + 1] = 2 * weight / area
    active = rhs[row, : stop + 1]
    if not np.isfinite(active).all() or not active.all():
        raise ValueError("unresolved axial source scale")
    return rhs


def _cylinder(x):
    """Regular and log-free parts of the gap solution for 0 <= x <= 2.

    See experiments/field/gap/method.md. Keep (1 - 2 J1(x)/x)/x²
    as a series to avoid subtracting nearly equal values for a thin wire.
    """
    h = u = v = 0.0
    term = -0.25
    for m in range(1, 16):
        h += 1 / m
        u -= term / (m + 1)
        v += term * (1 - 2 * m * h)
        term *= -x * x / (4 * (m + 1) ** 2)
    return 1 - x * x * u, u, v


def _recovered(k, gap, b, a, outer):
    """Recover source work from voltage tested on a larger concentric disk."""
    y, u, v = _cylinder(k * b)
    t, _, w = _cylinder(k * a)
    ratio = y / t
    scale = b / a
    local = -0.5 * y * y * log(scale) - u * (1 - ratio * scale**2) + y * (v - ratio * w)
    return ratio * outer + 1j * (ETA / pi) * k * gap * local


def _check(section, k, r, field, rhs, voltage, factor):
    """Check conditioning independently of the linear-system residual."""
    b = float(section.source_radius)
    value = voltage.detach().item()
    limit = _VOLTAGE_TOLERANCE * abs(value)
    # Even a single rounding of Q near unity can swamp the voltage.
    floor = float(_FLOAT.eps) * (float(section.span) / b / b) * (2 / abs(factor))
    if not isfinite(limit) or not floor < limit:
        raise ArithmeticError(
            "unresolved physical gap voltage. Check units and increase the source radius"
        )
    if r is None:
        return
    # Use the widest available disk with ka <= 2. No interpolation or
    # second solve is needed. A full-face source has no wider test.
    i = int(np.searchsorted(r, b))
    j = int(np.searchsorted(r, min(section.radius, 2 / k), side="right")) - 1
    a = float(r[j])
    if a > b:
        trace = torch.sum(rhs[i] * (1 - field[j].detach())).item()
        outer = (2 / factor) * (b / a) ** 2 * trace
        error = abs(_recovered(k, section.span, b, a, outer) - value)
        if not error <= limit:
            raise ArithmeticError(
                "physical gap voltage disagrees with a larger test disk by more than 0.1%. "
                "Refine the mesh or increase the source radius"
            )


def normalize(section: Section, k: float, field: torch.Tensor, rhs: torch.Tensor, *, r=None):
    """Return Q = 2 pi r H_phi and terminal current, both for 1 V peak.

    The reaction uses an ordinary transpose. Both raw arguments include
    the original inside and outside traces on the full half-section grid.
    """
    factor = _factor(k)
    if section.source_radius is None:
        return field, (2 / factor) * torch.sum(rhs * field)

    # For 1 A, V = 2(g/b² - DᵀQ)/factor. Since sum(D) = g/b², subtract
    # pointwise before reduction. Omitting the direct source work here
    # would discard the field of the impressed current itself.
    voltage = (2 / factor) * torch.sum(rhs * (1 - field))
    _check(section, k, r, field, rhs, voltage, factor)
    current = voltage.reciprocal()
    return field * current, current
