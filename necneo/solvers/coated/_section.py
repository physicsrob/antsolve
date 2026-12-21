"""Differential mode of two parallel round PEC conductors in unbounded air.

A bipolar air solution supplies all unperturbed harmonics. Match only the
change due to concentric insulation, retaining the derivative even at air.
See experiments/lab/transverse for the normalization and checks.
"""

from dataclasses import dataclass
from math import isfinite, tau
from numbers import Integral

import torch

from ..joint.budget import _positive
from ..joint.ports import voltage as _voltage
from ..joint.types import ETA, K_PER_HZ, _shape, _tensor

_C = tau / K_PER_HZ
_CHARGE = tau / (ETA * _C)
_TINY = torch.finfo(torch.float64).tiny


@dataclass(frozen=True, slots=True)
class RoundConductor:
    """Straight PEC core and optional concentric nonmagnetic insulation.

    Both radii are in metres. Omit outer_radius for a bare core. Give
    epsilon_r at the requested frequency, with a nonpositive imaginary
    part for passive material under the exp(+jωt) convention.
    """

    radius: float | torch.Tensor
    outer_radius: float | torch.Tensor | None = None
    epsilon_r: complex | torch.Tensor = 1.0


@dataclass(frozen=True, eq=False)
class LineSection:
    """Per-unit-length differential line parameters at a single frequency.

    Capacitance C is complex in F/m, including loss. Inductance L is in
    H/m. With peak differential voltage V the forward current is V/Z0,
    and the wave varies as exp(-gamma z). The two jacket vectors are in
    conductor order. capacitance_sensitivity holds the two complex partial
    derivatives dC/d(epsilon_r). Geometry is held fixed in those partials.

    relative_residual measures the linear equations. relative_change is
    the largest change in capacitance, jacket energies and interface field
    moments from floor(2*order/3) harmonics to order. Both diagnostics
    are dimensionless floats outside autodiff. Bare lines have order 0.
    """

    capacitance: torch.Tensor
    inductance: torch.Tensor
    characteristic_impedance: torch.Tensor
    propagation_constant: torch.Tensor
    phase_velocity: torch.Tensor
    effective_permittivity: torch.Tensor
    jacket_conductance: torch.Tensor
    capacitance_sensitivity: torch.Tensor
    order: int
    relative_residual: float
    relative_change: float

    @property
    def conductance(self):
        """Total dielectric shunt conductance per metre, in S/m."""
        return self.jacket_conductance.sum()

    @property
    def attenuation(self):
        """Forward amplitude attenuation in nepers per metre."""
        return self.propagation_constant.real

    def jacket_heat(self, voltage):
        """Two mean losses in W/m for a local peak differential voltage."""
        heat = 0.5 * self.jacket_conductance * _voltage(voltage, 1).abs().square()
        if not torch.isfinite(heat).all():
            raise ArithmeticError("nonfinite dielectric heat, rescale the voltage")
        return heat


def _scalar(value, name, *, real=True):
    if _shape(value, name) != ():
        raise ValueError(f"{name} must be a scalar")
    x = _tensor(value, name, real=real)
    if not torch.isfinite(x) or x.real <= 0 or (not real and x.imag > 0):
        if real:
            raise ValueError(f"{name} must be finite and positive")
        raise ValueError(f"{name} must have finite positive real and nonpositive imaginary parts")
    return x


def _wire(wire):
    if not isinstance(wire, RoundConductor):
        raise TypeError("expected a RoundConductor")
    a = _scalar(wire.radius, "radius")
    e = _scalar(wire.epsilon_r, "epsilon_r", real=False)
    if wire.outer_radius is None:
        if e != 1:
            raise ValueError("specify an outer_radius for insulation")
        return a, a, e
    b = _scalar(wire.outer_radius, "outer_radius")
    if b <= a:
        raise ValueError("outer_radius must exceed radius. Omit it for bare metal")
    return a, b, e


def _air(a, d):
    # The potential difference for charges +/- 2*pi*epsilon0 is
    # acosh((D²-a1²-a2²)/(2*a1*a2)). Compute acosh(1+x) via asinh
    # and the actual clearance to preserve a small positive gap.
    gap = (d - a.sum()) / d
    u = a / d
    span = 1 + u.sum()
    air = 2 * torch.asinh(torch.sqrt(gap * span) / (2 * u.sqrt().prod()))
    # Each bipolar focus lies a_i²/(D-displacement_j) from its axis.
    # denom_i = 2*(1-displacement_j/D) avoids subtracting close numbers.
    cross = torch.sqrt(gap * span * (gap + 2 * u).prod())
    denom = (gap + u) * (1 + u.flip(0)) + u.square() + cross
    return air, denom


@dataclass(frozen=True, eq=False)
class _Match:
    potential: torch.Tensor
    energy: torch.Tensor
    bilinear: torch.Tensor
    moment: torch.Tensor
    residual: float

    def monitor(self):
        return torch.cat((self.potential.reciprocal().reshape(1), self.energy, self.moment))


def _match(x, log_ratio, eps, air, denom, order):
    """Match cosines with each zero angle pointing toward the other wire.

    Normalize the local potentials by their own charge sign. Multiplying
    coefficients of degree n by sqrt(n) makes the two translation blocks
    transposes of one another, including for unequal radii.
    """
    n = torch.arange(1, order + 1, dtype=x.dtype, device=x.device)
    # A_nm = sqrt(n*m) (n+m-1)!/(n! m!) x_1^n x_2^m.
    # Combine exponents first. Neither large binomials nor small isolated
    # powers are materialized.
    log_power = n * x[:, None].log() + 0.5 * n.log() - torch.lgamma(n + 1)
    log_a = torch.lgamma(n[:, None] + n) + log_power[0, :, None] + log_power[1]
    translation = torch.exp(log_a).to(eps.dtype)
    t = torch.tanh(log_ratio[:, None] * n)
    e = eps[:, None]
    # Incident amplitudes from the exact vacuum image charges. R maps
    # incoming to outgoing sign-normalized moments. Compute R-R_air
    # analytically so a transparent layer gives exactly zero forcing.
    g0 = (2 * x / denom)[:, None] ** n / n.sqrt()
    reflection = (e - t) / (e + t)
    change = (2 * t / (1 + t)) * ((e - 1) / (e + t))
    load = (change * g0).flatten()
    eye = torch.eye(order, dtype=eps.dtype, device=eps.device)
    upper = torch.cat((eye, -reflection[0, :, None] * translation), dim=1)
    lower = torch.cat((-reflection[1, :, None] * translation.T, eye), dim=1)
    system = torch.cat((upper, lower))
    delta = torch.linalg.solve(system, load)
    with torch.no_grad():
        error = system.detach() @ delta.detach() - load.detach()
        residual = (error.abs().max() / load.detach().abs().max().clamp_min(_TINY)).item()
    if not isfinite(residual) or residual > 2e-10:
        raise ArithmeticError("unresolved transverse matching equations")
    first, second = delta.split(order)
    g = g0 + torch.stack((translation @ second, translation.T @ first))

    # Reciprocity eliminates the infinite air tail from the terminal
    # voltage. In the energy identity use |E|² for loss and E·E for the
    # material derivative. Both integrals are analytic on each annulus.
    potential = air - (log_ratio * ((eps - 1) / eps)).sum() - (g0 * change * g).sum()
    h = g / (e + t)
    energy = log_ratio / eps.abs().square() + (2 * t * h.abs().square()).sum(1)
    bilinear = log_ratio / eps.square() + (2 * t * h.square()).sum(1)
    moment = (n * g.abs().square()).sum(1)
    return _Match(potential, energy, bilinear, moment, residual)


def _converged(x, log_ratio, eps, air, denom, order):
    inputs = x, log_ratio, eps, air, denom
    with torch.no_grad():
        coarse = _match(*(v.detach() for v in inputs), order * 2 // 3).monitor()
    fine = _match(*inputs, order)
    values = fine.monitor().detach()
    step = ((values - coarse).abs() / values.abs().clamp_min(_TINY)).max().item()
    if not isfinite(step) or step > 1e-7:
        raise ArithmeticError(
            f"unresolved transverse harmonics at order {order} (relative change {step:.3g}). "
            "Increase order up to 512 or separate the conductors"
        )
    return fine, step


def solve(
    first: RoundConductor,
    second: RoundConductor,
    *,
    spacing,
    frequency_hz,
    order=64,
    max_matrix_bytes=None,
) -> LineSection:
    """Solve the differential quasi-TEM mode of two parallel PEC wires.

    Give centre spacing in metres. The exterior is air. Jackets must be
    disjoint with a positive air gap. For inhomogeneous material restrict
    k0*spacing*max(1, sqrt(abs(epsilon_r))) to 0.3. This scope limit does
    not quantify longitudinal dispersion. No conductor loss, ground,
    radiation, terminations or common-mode return is included.
    """
    if isinstance(order, bool) or not isinstance(order, Integral) or not 8 <= order <= 512:
        raise ValueError("order must be an integer from 8 through 512")
    order = int(order)
    d = _scalar(spacing, "spacing")
    f = _scalar(frequency_hz, "frequency_hz")
    a, b, eps = map(torch.stack, zip(_wire(first), _wire(second), strict=True))
    if d - b.sum() <= 64 * torch.finfo(d.dtype).eps * d:
        raise ValueError("spacing must leave a resolved positive air gap between the conductors")
    k = K_PER_HZ * f
    if k <= 0 or not torch.isfinite(tau * f):
        raise ValueError("unresolved frequency_hz")
    if (eps != 1).any() and k * d * eps.abs().max().clamp_min(1).sqrt() > 0.3:
        raise ValueError("electrical spacing exceeds the quasi-TEM scope limit of 0.3")
    if first.outer_radius is None and second.outer_radius is None:
        order = 0
    if max_matrix_bytes is not None:
        cap = _positive(max_matrix_bytes, "max_matrix_bytes")
        if 16 * (2 * order) ** 2 > cap:
            raise ValueError(f"transverse solve exceeds max_matrix_bytes={cap}")
    air, denom = _air(a, d)
    if order:
        log_ratio = torch.log1p((b - a) / a)
        fit, step = _converged(b / d, log_ratio, eps, air, denom, order)
        potential, energy, bilinear = fit.potential, fit.energy, fit.bilinear
        residual = fit.residual
    else:
        potential = air.to(eps.dtype)
        energy, bilinear = torch.zeros_like(a), torch.zeros_like(eps)
        residual = step = 0.0

    loss = -eps.imag * energy
    if (
        potential.real <= 0
        or potential.imag < 0
        or (loss < 0).any()
        or (potential.imag - loss.sum()).abs() > 1e-8 * loss.sum().clamp_min(_TINY)
    ):
        raise ArithmeticError("transverse solution fails dielectric passivity or power balance")

    capacitance = _CHARGE / potential
    inductance = (ETA / (tau * _C)) * air
    effective = air / potential
    index = effective.sqrt()
    impedance = (ETA / tau) * torch.sqrt(air * potential)
    propagation = 1j * k * index
    speed = _C / index.real
    conductance = tau * f * _CHARGE * loss / potential.abs().square()
    sensitivity = _CHARGE * bilinear / potential.square()
    scalars = torch.stack((capacitance, inductance, effective, impedance, propagation, speed))
    if (
        not torch.isfinite(scalars).all()
        or not torch.isfinite(conductance).all()
        or not torch.isfinite(sensitivity).all()
        or capacitance.real <= 0
        or inductance <= 0
        or propagation.real < 0
        or propagation.imag <= 0
    ):
        raise ArithmeticError("unresolved quasi-TEM line parameters")
    return LineSection(
        capacitance,
        inductance,
        impedance,
        propagation,
        speed,
        effective,
        conductance,
        sensitivity,
        order,
        residual,
        step,
    )
