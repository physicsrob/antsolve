"""Physical wires, requested intervals, internal cuts and impressed voltages.

Only these quantities cross into a wire formulation. No deck records, wavelength
scaling, basis coefficients or matrix indexing are needed to describe them.
"""

from collections.abc import Callable
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import accumulate, groupby
from math import ceil
from numbers import Integral
from typing import Protocol

import torch

from ..design.physical import PerfectGround, Soil
from ..kernels.incident import PlaneWave
from ..kernels.somnec import GroundTable
from ..model import Model, Patch, RadialScreen


@dataclass(frozen=True, eq=False)
class Wires:
    """Connected, oriented straight legs in metres, including any driven metal."""

    points_m: tuple[torch.Tensor, ...]
    ends: tuple[tuple[int, int], ...]
    radii_m: tuple[torch.Tensor, ...]

    @classmethod
    def from_model(cls, model: Model):
        """Use the split spans and reconciled endpoints of a resolved model."""
        nodes = {}

        def index(p):
            return nodes.setdefault(p, len(nodes))

        ends = tuple((index(w.a), index(w.b)) for w in model.wires)

        def tensor(x):
            return torch.tensor(x, device="cpu", dtype=torch.float64)

        return cls(tuple(map(tensor, nodes)), ends, tuple(tensor(w.radius) for w in model.wires))


@dataclass(frozen=True)
class Voltage:
    """Uniform peak voltage rise between two fractions of an oriented physical leg."""

    leg: int
    peak_v: complex
    start: Fraction = Fraction(0)
    end: Fraction = Fraction(1)


@dataclass(frozen=True)
class ChargeDiscontinuity:
    """Peak voltage at one interior boundary of a single straight wire."""

    position: Fraction
    peak_v: complex


@dataclass(frozen=True)
class _LumpedRLC:
    leg: int
    resistance_ohm: float
    inductance_h: float
    capacitance_f: float
    start: Fraction = Fraction(0)
    end: Fraction = Fraction(1)


@dataclass(frozen=True)
class Series(_LumpedRLC):
    """One series RLC component spanning a fixed interval."""


@dataclass(frozen=True)
class Parallel(_LumpedRLC):
    """One parallel RLC component spanning a fixed interval."""


@dataclass(frozen=True)
class FixedImpedance:
    leg: int
    impedance_ohm: complex
    start: Fraction = Fraction(0)
    end: Fraction = Fraction(1)


@dataclass(frozen=True)
class Distributed:
    """RLC values per metre on one specified interval of a wire."""

    leg: int
    resistance_ohm_per_m: float
    inductance_h_per_m: float
    capacitance_f_per_m: float
    start: Fraction = Fraction(0)
    end: Fraction = Fraction(1)
    parallel: bool = False


@dataclass(frozen=True)
class Conductivity:
    leg: int
    conductivity_s_per_m: float
    start: Fraction = Fraction(0)
    end: Fraction = Fraction(1)


Load = Series | Parallel | FixedImpedance | Distributed | Conductivity


@dataclass(frozen=True, kw_only=True)
class Conditions:
    """Inputs held fixed during preparation and subsequent changes of drive."""

    loads: tuple[Load, ...] = ()
    ground: Soil | PerfectGround | tuple[float, float] | None = None
    patches: tuple[Patch, ...] = ()
    # One-based original interval, signed end and first of four joined patches.
    patch_connections: tuple[tuple[int, int, int], ...] = ()
    screen: RadialScreen | None = None
    plane_connections: bool = False
    extended_kernel: bool = False
    cutoff_wavelengths: float | None = None
    sommerfeld_table: GroundTable | None = None
    magnetic_via_curl: bool = False
    # None leaves a direct preparation open to any later discontinuity drive.
    # Deck and design callers know the possible positions before assembly.
    jump_positions: tuple[Fraction, ...] | None = None


Subdivisions = int | tuple[int, ...]
MAX_WIRE_INTERVALS = 4096


def checked_subdivisions(value: Subdivisions) -> Subdivisions:
    """Validate a call even if it contains no solve or takes the installed route."""
    parts = value if isinstance(value, tuple) else (value,)
    if not parts or any(isinstance(p, bool) or not isinstance(p, Integral) or p < 1 for p in parts):
        raise ValueError("subdivisions needs a positive integer or one per input interval")
    parts = tuple(map(int, parts))
    if sum(parts) > MAX_WIRE_INTERVALS:
        raise ValueError(f"subdivision exceeds {MAX_WIRE_INTERVALS} internal wire intervals")
    return parts if isinstance(value, tuple) else parts[0]


@dataclass(frozen=True)
class Sampling:
    """Original equal intervals per leg and child counts per original interval."""

    counts: tuple[int, ...]
    parts: tuple[int, ...]
    # Only intervals containing unequal pieces have an entry. Fractions
    # avoid guessing whether a boundary lies on a requested point.
    widths: dict[int, tuple[Fraction, ...]] = field(default_factory=dict, hash=False)
    corner_joints: tuple[int, ...] | None = None

    def spans(self, first, count):
        """Yield runs of equal length as (number, end fraction of the leg)."""

        def lengths():
            for i in range(first, first + count):
                if i in self.widths:
                    yield from self.widths[i]
                else:
                    n = self.parts[i]
                    yield from (Fraction(1, n),) * n

        stop = Fraction(0)
        for step, group in groupby(lengths()):
            n = sum(1 for _ in group)
            stop += n * step
            yield n, stop / count

    def stations(self):
        """Return both traces at a midpoint, or the same interior value twice.

        The local coordinate runs from -1 to +1 on the containing piece.
        """
        base = 0
        for i, n in enumerate(self.parts):
            if i not in self.widths:
                yield base + (n - 1) // 2, base + n // 2, 1 - n % 2, n % 2 - 1
            else:
                left = Fraction(0)
                for j, step in enumerate(self.widths[i]):
                    right = left + step
                    if 2 * right == 1:
                        yield base + j, base + j + 1, 1, -1
                        break
                    if 2 * right > 1:
                        s = float((1 - 2 * left) / step - 1)
                        yield base + j, base + j, s, s
                        break
                    left = right
            base += n

    @classmethod
    def from_counts(cls, counts: tuple[int, ...], subdivisions: Subdivisions):
        n = sum(counts)
        if counts and not 0 < n <= MAX_WIRE_INTERVALS:
            raise ValueError(f"expected 1 to {MAX_WIRE_INTERVALS} wire intervals")
        parts = subdivisions if isinstance(subdivisions, tuple) else (subdivisions,) * n
        if len(parts) != n:
            raise ValueError("subdivisions needs one count per input interval")
        if sum(parts) > MAX_WIRE_INTERVALS:
            raise ValueError(f"subdivision exceeds {MAX_WIRE_INTERVALS} internal wire intervals")
        return cls(counts, parts)

    def voltage_on_segment(self, number: int, peak_v: complex) -> Voltage:
        """Resolve one absolute one-based EX 0 address on the original geometry."""
        index = number - 1
        for leg, count in enumerate(self.counts):
            if 0 <= index < count:
                return Voltage(leg, peak_v, Fraction(index, count), Fraction(index + 1, count))
            index -= count
        raise ValueError("source outside the wire geometry")

    def weights(self, sources: tuple[Voltage | Load, ...]):
        """One sparse column per port. Apply the same weights to V and to I.

        Locate endpoints on the internal cuts, even if a reporting interval
        straddles an endpoint. Every piece gets its length fraction.
        """
        offsets = tuple(accumulate(self.parts, initial=0))
        starts = tuple(accumulate(self.counts, initial=0))
        for source in sources:
            leg = source.leg
            if not 0 <= leg < len(self.counts) or not 0 <= source.start < source.end <= 1:
                raise ValueError("voltage outside the wire geometry")

            def locate(x):
                i = starts[leg] + int(x)
                if x.denominator == 1:
                    return offsets[i]
                if i in self.widths:
                    for j, u in enumerate(accumulate(self.widths[i]), 1):
                        if u == x - int(x):
                            return offsets[i] + j
                    raise ValueError("the mesh must preserve both voltage endpoints")
                within = (x - int(x)) * self.parts[i]
                if within.denominator != 1:
                    raise ValueError("the mesh must preserve both voltage endpoints")
                return offsets[i] + int(within)

            a, b = source.start * self.counts[leg], source.end * self.counts[leg]
            start, end = locate(a), locate(b)
            length = b - a
            # A distributed load can yield one request per original interval.
            # Visit just the covered intervals instead of rescanning the leg.
            weights = []
            for i in range(starts[leg] + int(a), starts[leg] + ceil(b)):
                lo, hi = max(start, offsets[i]), min(end, offsets[i + 1])
                if i in self.widths:
                    pieces = self.widths[i][lo - offsets[i] : hi - offsets[i]]
                    weights.extend(float(u / length) for u in pieces)
                else:
                    weights.extend([float(1 / (length * self.parts[i]))] * (hi - lo))
            yield slice(start, end), weights


class Response(Protocol):
    """Physical samples from one drive, still bound to the solved geometry."""

    port_currents_a: torch.Tensor
    segment_currents_a: torch.Tensor
    line_charge_c_per_m: torch.Tensor
    patch_currents_a_per_m: torch.Tensor
    loss_w: torch.Tensor
    multiply_loaded: bool

    def far_field(
        self, theta_rad: torch.Tensor, phi_rad: torch.Tensor, *, mode: int = 0, cliff=None
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Paired complex rE components in volts, for flat paired directions."""
        ...

    def ground_wave(
        self, rho_m: torch.Tensor, phi_rad: torch.Tensor, height_m: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Complex Etheta, Ephi and Er in V/m on a cylindrical grid."""
        ...

    def near_field(self, points_m, kind: str):
        """Cartesian complex E or H, in V/m or A/m, at host positions."""
        ...


@dataclass(frozen=True, eq=False)
class Multiport:
    """Unit drives at physical intervals. Rows measure current, columns apply voltage."""

    admittance_s: torch.Tensor
    excite: Callable[[torch.Tensor], Response]


class Prepared(Protocol):
    """A fixed structure, sampling, frequency and method. Reusable across drives."""

    fill_seconds: float
    factor_seconds: float

    def excite(self, sources: tuple[Voltage, ...]) -> Response: ...

    def illuminate(self, wave: PlaneWave) -> Response: ...

    def discontinuity(self, source: ChargeDiscontinuity) -> Response: ...

    def multiport(self, unit_sources: tuple[Voltage, ...]) -> Multiport: ...


def excite(system: Prepared, sources: tuple[Voltage, ...], sampling: Sampling) -> Response:
    """Validate measurements before an incorrect vector can become a plausible report."""
    return checked_response(system.excite(sources), len(sources), sampling)


def checked_response(result: Response, ports: int, sampling: Sampling) -> Response:
    """Check one combined drive, regardless of how its voltages were found."""
    for label, values, count in (
        ("port currents", result.port_currents_a, ports),
        ("wire currents", result.segment_currents_a, len(sampling.parts)),
        ("line charge", result.line_charge_c_per_m, len(sampling.parts)),
    ):
        if (
            not torch.is_tensor(values)
            or values.device.type != "cpu"
            or values.dtype != torch.complex128
            or values.shape != (count,)
        ):
            raise ValueError(f"expected {count} complex128 {label} values on the CPU")
        if not torch.isfinite(values).all():
            raise ArithmeticError(f"nonfinite {label}")
    loss = result.loss_w
    if (
        not torch.is_tensor(loss)
        or loss.device.type != "cpu"
        or loss.dtype != torch.float64
        or loss.ndim != 0
    ):
        raise ValueError("expected scalar float64 load power on the CPU")
    if not torch.isfinite(loss):
        raise ArithmeticError("nonfinite load power")
    if type(result.multiply_loaded) is not bool:
        raise ValueError("expected a boolean load overlap flag")
    return result


def far_field(response: Response, theta: torch.Tensor, phi: torch.Tensor, *, mode=0, cliff=None):
    """The two polarizations must each cover the exact direction batch."""
    components = (
        response.far_field(theta, phi, mode=mode, cliff=cliff)
        if mode
        else response.far_field(theta, phi)
    )
    if not isinstance(components, tuple) or len(components) != 2:
        raise ValueError("expected two field polarizations")
    for value in components:
        if (
            not torch.is_tensor(value)
            or value.shape != theta.shape
            or value.dtype != torch.complex128
            or value.device.type != "cpu"
        ):
            raise ValueError("expected one complex128 field per direction on the CPU")
    return components
