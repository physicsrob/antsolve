"""Public quantities from the fixed-geometry meridian solve."""

from dataclasses import dataclass, replace
from numbers import Integral

import torch

from .._conventions import (
    K_PER_HZ,
    _coordinates,
    _positive,
    _shape,
    _tensor,
    accepted,
    voltage as _voltage,
)
from . import AirGap, Jacket, VoltageSpan
from ._types import Field, Section


@dataclass(frozen=True, eq=False)
class _Solution:
    """Peak voltages and currents. Only the jacket can dissipate power."""

    voltage: torch.Tensor
    _unit: Field

    @property
    def current(self):
        """Current in the source in amperes along positive z."""
        return self._unit.current * self.voltage

    @property
    def impedance(self):
        """Input impedance in ohms."""
        if self._unit.current == 0:
            raise ArithmeticError("the solved port current is zero")
        return 1 / self._unit.current

    @property
    def relative_residual(self):
        """Relative equation residual on this mesh."""
        return self._unit.residual

    @property
    def accepted_power(self):
        """Real power supplied by the feed, in watts."""
        return accepted(self.voltage, self.current)

    def far_field(self, directions):
        """Complex Cartesian r exp(+jkr) E in volts. Give fixed unit vectors."""
        from ._radiation import far

        return self.voltage * far(self._unit, directions)

    def absorbed_power(self):
        """Dielectric heat throughout the finite jacket, in watts."""
        return self._unit.heat * self.voltage.abs().square()

    def radiated_power(self, *, order=16):
        """Integrate the outgoing pattern in watts, independently of port work."""
        from ._radiation import radiated

        return radiated(self._unit, order) * self.voltage.abs().square()


@dataclass(frozen=True, eq=False)
class DipoleSolution(_Solution):
    """Driven dipole, with the terminal at its centre."""


def _fixed(value, name, *, zero=False):
    if _shape(value, name) != ():
        raise ValueError(f"{name} must be a fixed scalar in SI units")
    x = _coordinates(value, name=name, limit=1).item()
    if x < 0 or not (zero or x):
        raise ValueError(f"{name} must be {'nonnegative' if zero else 'positive'}")
    return float(x)


def _section(length, radius, feed, jacket):
    length = _fixed(length, "length")
    radius = _fixed(radius, "radius")
    if not isinstance(feed, (AirGap, VoltageSpan)):
        raise ValueError("feed must be an AirGap or VoltageSpan")
    g = _fixed(feed.width, "feed width")
    if g >= length:
        raise ValueError("feed width must be smaller than total length")
    b = None
    if isinstance(feed, AirGap):
        b = _fixed(feed.source_radius, "source_radius")
        if b > radius:
            raise ValueError("source_radius must fit on each facing disk")
    return _jacket(Section(length, radius, g, b), jacket, 0 if b is None else g / 2)


def _jacket(section, jacket, z0):
    if jacket is None:
        return section, _tensor(1, "epsilon_r")
    length, radius = section.length, section.radius
    if not isinstance(jacket, Jacket):
        raise ValueError("jacket must be a Jacket or None")
    if jacket.intervals is not None:
        raise ValueError("jacket intervals require a routed RoundTube. Use start and end here.")
    r = radius if jacket.inner_radius is None else _fixed(jacket.inner_radius, "inner_radius")
    outer = _fixed(jacket.outer_radius, "outer_radius")
    if jacket.start is not None:
        z0 = _fixed(jacket.start, "start", zero=True)
    z1 = length / 2 if jacket.end is None else _fixed(jacket.end, "end")
    if not radius <= r < outer:
        raise ValueError("jacket requires radius <= inner_radius < outer_radius")
    if not z0 < z1 <= length / 2:
        raise ValueError("jacket requires 0 <= start < end <= length / 2")
    if _shape(jacket.epsilon_r, "epsilon_r") != ():
        raise ValueError("epsilon_r must be a scalar relative permittivity")
    eps = _tensor(jacket.epsilon_r, "epsilon_r")
    if not (torch.isfinite(eps) and eps.real > 0 and eps.imag <= 0):
        raise ValueError("epsilon_r needs finite positive real and nonpositive imaginary parts")
    return replace(section, inner=r, outer=outer, start=z0, end=z1), eps


def solve(
    *, length, radius, frequency_hz, feed, jacket, voltage, level, limit_bytes, max_matrix_bytes
):
    f = _fixed(frequency_hz, "frequency_hz")
    if not f * K_PER_HZ:
        raise ValueError("frequency_hz must give a positive wave number")
    section, eps = _section(length, radius, feed, jacket)
    v = _voltage(voltage, 1)
    if v == 0:
        raise ValueError("a driven dipole requires nonzero voltage")
    if isinstance(level, bool) or not isinstance(level, Integral) or not 1 <= level <= 3:
        raise ValueError("level must be an integer from 1 to 3")
    limit = _positive(limit_bytes, "limit_bytes")
    from . import _meridian

    field = _meridian.solve(
        section, f * K_PER_HZ, eps, int(level), limit, max_matrix_bytes=max_matrix_bytes
    )
    if not torch.isfinite(field.current * v) or not torch.isfinite(field.heat * v.abs().square()):
        raise ArithmeticError("nonfinite solution, rescale the excitation")
    return DipoleSolution(v, field)
