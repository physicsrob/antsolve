"""Reciprocal NEC-2 two-ports on the wire terminals of an assembled structure."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite, sqrt
from typing import TYPE_CHECKING, Iterable

import torch

from .kernels.factr import factr

if TYPE_CHECKING:
    from .kernels import Geometry, Plan
    from .kernels.extension import Factor


@dataclass(frozen=True)
class Network:
    """A resolved NT or TL card with one-based absolute segment numbers."""

    kind: str
    first: int
    second: int
    values: tuple[float, ...]

    def __post_init__(self):
        if self.kind not in ("NT", "TL"):
            raise ValueError("Expected an NT or TL card")
        if any(type(i) is not int or i < 1 for i in (self.first, self.second)):
            raise ValueError("Expected positive absolute segment numbers")
        if self.first == self.second:
            raise ValueError("Coincident network terminals")
        if len(self.values) != 6 or not all(map(isfinite, self.values)):
            raise ValueError("Expected six finite network parameters")
        if self.kind == "TL" and self.values[0] == 0:
            raise ValueError("Zero characteristic impedance")

    @property
    def line_type(self) -> str | None:
        if self.kind == "TL":
            return "CROSSED" if self.values[0] < 0 else "STRAIGHT"
        return None

    @property
    def display_values(self) -> tuple[float, ...]:
        if self.kind == "TL":
            return (abs(self.values[0]), *self.values[1:])
        return self.values


@dataclass(frozen=True)
class Asymmetry:
    """NETWK relative errors and the one-based segment pair at the maximum."""

    first: int
    second: int
    maximum: float
    rms: float


def _asymmetry(wire, order, loc):
    """Read the unmodified terminal response, observing at i and driving at j."""
    n = len(order)
    if not 2 <= n <= 30:
        raise ValueError("Expected 2 to 30 distinct segments for the asymmetry diagnostic")
    # NETWK drives a unit field, then divides by that segment's length.
    # Our unit-voltage columns differ from those values by a common sign.
    y = wire.detach().tolist()
    peak = total = 0.0
    for i, first in enumerate(order):
        for second in order[:i]:
            a, b = loc[first], loc[second]
            if not y[a][b]:
                raise ArithmeticError(f"Undefined relative asymmetry at segments {first}, {second}")
            error = abs((y[a][b] - y[b][a]) / y[a][b])
            total += error * error
            if error >= peak:  # NETWK retains the last pair in a tie.
                peak, pair = error, (first, second)
    if not isfinite(total):
        raise ArithmeticError("Nonfinite relative asymmetry")
    return Asymmetry(*pair, peak, sqrt(2 * total / (n * (n - 1))))


@dataclass(frozen=True)
class NetworkResult:
    """Single-frequency solution. Terminal arrays follow NEC-2 report order."""

    networks: tuple[Network, ...]
    abc: tuple[torch.Tensor, torch.Tensor, torch.Tensor]
    patch_coefficients: torch.Tensor
    wire_current: torch.Tensor
    source_current: torch.Tensor
    accepted_power: torch.Tensor
    network_loss: torch.Tensor
    kcl_error: torch.Tensor
    terminal_segments: tuple[int, ...]
    terminal_voltage: torch.Tensor
    terminal_current: torch.Tensor
    terminal_power: torch.Tensor
    asymmetry: Asymmetry | None = None
    network_pivots: tuple[tuple[int, float], ...] = ()


def _admittance(card: Network, geometry: Geometry, two_pi: float):
    """Return the printed card and reciprocal entries Y11, Y12, Y22 in siemens."""
    v = card.values
    if card.kind == "NT":
        return card, complex(*v[:2]), complex(*v[2:4]), complex(*v[4:])

    z0, length = v[:2]
    if length <= 0:
        a, b = geometry.center[card.first - 1], geometry.center[card.second - 1]
        waves = torch.linalg.vector_norm(a - b)
        meters = float((waves * geometry.wavelength).detach())
        card = replace(card, values=(z0, meters, *v[2:]))
    else:
        waves = length / geometry.wavelength
    # Test in cycles. The rounded 2*pi in NETWK shifts sin(pi) away from zero.
    half_waves = 2 * waves
    if (half_waves - half_waves.round()).abs() < 1e-10:
        raise ArithmeticError("Half-wave transmission line requires a voltage constraint")
    phase = two_pi * waves
    mutual = 1j / (abs(z0) * phase.sin())
    diagonal = -mutual * phase.cos()
    return (
        card,
        diagonal + complex(*v[2:4]),
        mutual if z0 > 0 else -mutual,
        diagonal + complex(*v[4:]),
    )


@torch.no_grad()
def _network_pivots(block, lengths):
    """Small FACTR pivots for NETWK's unit-field equations.

    Changing from unit gap voltages to unit fields multiplies each floating
    column by minus its segment length in wavelengths. Only the diagnostic
    uses that matrix. The original voltage solve stays on its autograd path.
    """
    scaled = -block * lengths
    lu = scaled if len(block) == 1 else factr(scaled)[0]
    diagonal = lu.diagonal()
    squared = diagonal.real.square() + diagonal.imag.square()
    return tuple((i, v) for i, v in enumerate(squared.tolist(), 1) if v < 1e-10)


def _floating_voltages(wire, circuit, drive, lengths):
    """Enforce zero external current at every floating junction."""
    d = len(drive)
    total = wire + circuit
    block = total[d:, d:]
    scale = torch.maximum(wire[d:, d:].abs().amax(), circuit[d:, d:].abs().amax())
    if block.abs().amax() <= 1e-12 * scale or not torch.linalg.cond(block) <= 1e12:
        raise ArithmeticError("Poorly conditioned floating terminals")
    voltages = torch.linalg.solve(block, -(total[d:, :d] @ drive))
    return voltages, _network_pivots(block, lengths)


@dataclass(frozen=True, eq=False)
class _Measurements:
    source_current: torch.Tensor
    network_loss: torch.Tensor
    kcl_error: torch.Tensor
    terminal_voltage: torch.Tensor
    terminal_current: torch.Tensor


class Circuit:
    """NT/TL connections on the original wire intervals at one frequency.

    Use `segments` for both axes of the antenna admittance and for the
    combined response. Driven ports come first, followed by floating ones.
    The antenna owns the definition of current at each of those ports.
    """

    def __init__(
        self,
        networks: Iterable[Network],
        feeds: tuple[int, ...],
        geometry: Geometry,
        drive: torch.Tensor,
        two_pi: float,
    ):
        cards = tuple(networks)
        if not cards:
            raise ValueError("Expected at least one network")
        if not feeds or len(set(feeds)) != len(feeds) or drive.shape != (len(feeds),):
            raise ValueError("Expected distinct voltage sources")
        if any(type(s) is not int or not 1 <= s <= len(geometry.length) for s in feeds):
            raise ValueError("Source segment out of range")
        if not drive.is_complex() or drive.device != geometry.length.device:
            raise ValueError("expected complex drive voltages on the geometry device")
        if not torch.isfinite(drive).all():
            raise ArithmeticError("nonfinite drive voltage")
        terminals = dict.fromkeys(s for card in cards for s in (card.first, card.second))
        if max(terminals) > len(geometry.length):
            raise ValueError("Network segment out of range")
        floating = tuple(s for s in terminals if s not in feeds)
        connected = tuple(s for s in terminals if s in feeds)
        self.segments = feeds + floating
        self._drive = drive
        self._loc = {s: i for i, s in enumerate(self.segments)}
        self._lengths = geometry.length[[s - 1 for s in floating]]
        # NETWK uses two different orderings for the diagnostic and the report.
        self._order = tuple(terminals) + tuple(s for s in feeds if s not in terminals)
        self.terminal_segments = floating + connected
        self._rows = [self._loc[s] for s in self.terminal_segments]
        circuit = drive.new_zeros((len(self.segments), len(self.segments)))
        declarations = []
        for card in cards:
            i, j = self._loc[card.first], self._loc[card.second]
            resolved, y11, y12, y22 = _admittance(card, geometry, two_pi)
            declarations.append(resolved)
            circuit[i, i] += y11
            circuit[i, j] += y12
            circuit[j, i] += y12
            circuit[j, j] += y22
        self._admittance = circuit
        # Group cards by type, starting with the first kind encountered.
        declarations.sort(key=lambda card: card.kind != cards[0].kind)
        self.networks = tuple(declarations)

    def voltages(self, wire: torch.Tensor, *, asymmetry: bool = False):
        """Find the floating voltages from the bare antenna admittance in siemens."""
        circuit = self._admittance
        if (
            wire.shape != circuit.shape
            or wire.device != circuit.device
            or wire.dtype != circuit.dtype
        ):
            raise ValueError("expected a square antenna admittance matching the terminal voltages")
        if not torch.isfinite(wire).all():
            raise ArithmeticError("nonfinite antenna admittance")
        diagnostic = _asymmetry(wire, self._order, self._loc) if asymmetry else None
        if not len(self._lengths):
            return self._drive, diagnostic, ()
        extra, pivots = _floating_voltages(wire, circuit, self._drive, self._lengths)
        return torch.cat((self._drive, extra)), diagnostic, pivots

    def measure(self, voltage: torch.Tensor, wire_current: torch.Tensor) -> _Measurements:
        """Check KCL against the actual combined response, including any roundoff."""
        for value in (voltage, wire_current):
            if (
                value.shape != (len(self.segments),)
                or value.dtype != self._drive.dtype
                or value.device != self._drive.device
            ):
                raise ValueError(
                    "expected one matching complex voltage and current per antenna port"
                )
        circuit_current = self._admittance @ voltage
        total = wire_current + circuit_current
        if not torch.isfinite(total).all():
            raise ArithmeticError("nonfinite terminal current")
        source = total[: len(self._drive)]
        residual = torch.linalg.vector_norm(total[len(self._drive) :])
        kcl_error = residual / torch.linalg.vector_norm(source).clamp_min(1e-30)
        if not kcl_error <= 1e-10:
            raise ArithmeticError("Excessive circuit residual")
        loss = torch.vdot(voltage, circuit_current).real / 2
        if not torch.isfinite(loss):
            raise ArithmeticError("nonfinite network loss")
        return _Measurements(source, loss, kcl_error, voltage[self._rows], wire_current[self._rows])


def solve_network(
    plan: Plan,
    geometry: Geometry,
    basis,
    matrix: torch.Tensor | Factor,
    networks: Iterable[Network],
    *,
    patch_count: int = 0,
    factors: tuple[torch.Tensor, torch.Tensor] | None = None,
    asymmetry: bool = False,
) -> NetworkResult:
    """Solve all NT/TL cards together using one factorization of the structure matrix.

    The last 2 * patch_count unknowns are the T1/T2 surface coefficients.
    Drive voltages are applied at wire segments alone. Solve for the full
    coupled structure for every independent terminal drive.

    The matrix or solve object must already include any segment loads. Optional LU factors
    must be from torch.linalg.lu_factor of this matrix. Source currents are
    in plan.feeds order. Connection-point currents are wire currents in amperes.
    Request the EX I4=10 diagnostic with asymmetry=True.
    """
    size = plan.n + 2 * patch_count
    dense = isinstance(matrix, torch.Tensor)
    if patch_count < 0 or geometry.center.ndim != 2 or (dense and matrix.shape != (size, size)):
        raise ValueError("Expected one geometry and frequency")
    feeds = tuple(i + 1 for i in plan.feeds)
    drive = plan.voltage[plan.feeds]
    circuit = Circuit(networks, feeds, geometry, drive, plan.profile.two_pi)

    # Columns of the antenna admittance come from unit gap voltages.
    indices = torch.tensor(circuit.segments, device=drive.device) - 1
    unit = (indices[:, None] == plan.idx).to(drive.dtype)
    rhs = plan.rhs(geometry, unit).T
    if patch_count:
        rhs = torch.cat((rhs, rhs.new_zeros((2 * patch_count, len(circuit.segments)))))
    if not dense:
        if factors is not None:
            raise ValueError("pass either a structure solve or a matrix and optional factors")
        weights = matrix.solve(rhs)
    elif factors is None:
        weights = torch.linalg.solve(matrix, rhs)
    else:
        weights = torch.linalg.lu_solve(*factors, rhs)
    columns = plan.currents(geometry, basis, weights[: plan.n].T)
    wire = (columns[0] + columns[2]).T[indices]
    voltage, diagnostic, pivots = circuit.voltages(wire, asymmetry=asymmetry)
    abc = tuple(voltage @ component for component in columns)
    wire_current = abc[0] + abc[2]
    measured = circuit.measure(voltage, wire_current[indices])
    return NetworkResult(
        networks=circuit.networks,
        abc=abc,
        patch_coefficients=weights[plan.n :] @ voltage,
        wire_current=wire_current,
        source_current=measured.source_current,
        accepted_power=torch.vdot(drive, measured.source_current).real / 2,
        network_loss=measured.network_loss,
        kcl_error=measured.kcl_error,
        terminal_segments=circuit.terminal_segments,
        terminal_voltage=measured.terminal_voltage,
        terminal_current=measured.terminal_current,
        terminal_power=(measured.terminal_voltage.conj() * measured.terminal_current).real / 2,
        asymmetry=diagnostic,
        network_pivots=pivots,
    )
