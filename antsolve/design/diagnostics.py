"""Optional measurements of a bound solution, outside autograd and without remeshing."""

from dataclasses import KW_ONLY, dataclass
from itertools import pairwise
import math
from numbers import Integral
from typing import NamedTuple

import numpy as np
from numpy.typing import ArrayLike
import torch

from ..kernels.angular import balance_orders as _balance_orders
from ..kernels.angular import soil_orders as _soil_orders
from . import _flux
from ._power import AirPower, integrated_power, minimum_order
from .mesh import Mesh
from .physical import PerfectGround, Scalar, Soil, scalar
from .solver import Solution, _Subdivisions, _finite, _power_order, _real

__all__ = [
    "AirPower",
    "BoxFlux",
    "MeshChange",
    "PowerBalance",
    "SurfaceRing",
    "air_power",
    "box_flux",
    "mesh_change",
    "power_balance",
    "surface_ring",
]


@dataclass(frozen=True, eq=False, slots=True)
class PowerBalance:
    """Port work, dissipated power and two field integrals in watts per frequency."""

    orders: tuple[int, int]
    accepted_w: torch.Tensor
    coarse_far_w: torch.Tensor
    far_w: torch.Tensor
    _: KW_ONLY
    load_loss_w: torch.Tensor | None = None
    # Total heat in dielectric solids at the higher order, then the change
    # of each solid, higher minus lower order, in dielectric mapping order.
    absorbed_w: torch.Tensor | None = None
    absorbed_changes_w: tuple[torch.Tensor, ...] = ()

    @property
    def residual_w(self) -> torch.Tensor:
        """Outgoing power plus dissipated power minus signed accepted power, in watts."""
        loss = 0.0 if self.load_loss_w is None else self.load_loss_w
        if self.absorbed_w is not None:
            loss = loss + self.absorbed_w
        return _finite(self.far_w + loss - self.accepted_w, "power residual")

    @property
    def quadrature_change_w(self) -> torch.Tensor:
        """Higher minus lower order in watts. The difference measures sampling sensitivity.

        Dielectric heat depends on the order and is included in the change.
        """
        return sum(self.absorbed_changes_w, self.far_w - self.coarse_far_w)


def _integer(value: object) -> bool:
    return isinstance(value, Integral) and not isinstance(value, bool)


def _orders(orders):
    message = "provide two increasing positive integer orders"
    try:
        low, high = orders
    except (TypeError, ValueError) as exc:
        raise ValueError(message) from exc
    if not (_integer(low) and _integer(high) and 0 < low < high):
        raise ValueError(message)
    # Convert before doubling an order supplied as a narrow NumPy integer.
    return int(low), int(high)


def _far_power(solution: Solution, n: int, *, detach: bool) -> torch.Tensor:
    def project(theta, phi):
        deg = solution.radians_per_degree
        return solution.far_field(azimuth_deg=phi / deg, elevation_deg=90 - theta / deg)

    return integrated_power(
        project, n, solution.wave_impedance_ohm, upper=solution.ground is not None, detach=detach
    )


def _wire_power(solution: Solution, orders, *, detach: bool) -> PowerBalance | AirPower:
    """Reuse the same angular rules for live and detached power measurements."""
    minimum = None
    if isinstance(solution.ground, Soil):
        points = [(p.x, p.y, p.z) for route in solution.wires.values() for p in route.points]
        wavelength = solution._profile.wavelength(solution.frequency_hz.detach() / 1e6)
        minimum = minimum_order(points, wavelength)
    solids = solution._solid_bounds()
    if orders is not None:
        low, high = _orders(orders)
        if solids:
            _power_order(low)
            _power_order(high)
    elif minimum is not None:
        low, high = _soil_orders(minimum.max().item())
    else:
        low, high = _balance_orders(solution._power_kd())
    accepted, loss = solution.accepted_power_w, solution.load_loss_w
    if detach:
        # no_grad alone would retain forward-mode tangents.
        accepted, loss = accepted.detach(), loss.detach()
    coarse = _far_power(solution, low, detach=detach)
    fine = _far_power(solution, high, detach=detach)
    if minimum is not None:
        return AirPower((low, high), accepted, loss, coarse, fine, minimum)
    if not solids:
        return PowerBalance((low, high), accepted, coarse, fine, load_loss_w=loss)
    first = solution.absorbed_powers_w(order=low)
    last = solution.absorbed_powers_w(order=high)
    if detach:
        first, last = ({name: w.detach() for name, w in p.items()} for p in (first, last))
    return PowerBalance(
        (low, high),
        accepted,
        coarse,
        fine,
        load_loss_w=loss,
        absorbed_w=_finite(sum(last.values()), "absorbed power"),
        absorbed_changes_w=tuple(last[name] - first[name] for name in last),
    )


@torch.no_grad()
def air_power(solution: Solution, *, orders: tuple[int, int] | None = None) -> AirPower:
    """Check whether the upper hemisphere receives more power than is available.

    Use a voltage-driven wire solution over Soil. Integrate both rE components
    at two orders, with n nodes in cos(theta) and 2n azimuths for order n.
    The default finer order starts at 24 and covers the largest minimum_order
    in the sweep. Above 128, supply two increasing positive orders explicitly.
    Increase the orders if the finer order is below minimum_order or the
    angular change is appreciable. A resolved excess must exceed both 0.1%
    of available power and four times the quadrature change. Use power_balance
    for the equality check in free space or over a perfect plane.
    """
    if not isinstance(solution.ground, Soil):
        raise ValueError("air power requires Soil")
    return _wire_power(solution, orders, detach=True)


@torch.no_grad()
def power_balance(solution: Solution, *, orders: tuple[int, int] | None = None) -> PowerBalance:
    """Compare port work with radiated and dissipated power.

    The default orders grow with electrical size, including the image over
    a perfect conductor. The coarser rule probes sampling sensitivity.
    Agreement alone does not establish accuracy. To fix the grids, give two
    increasing positive orders. Each order n uses n Gauss–Legendre
    nodes in cos(theta) and 2n equally spaced azimuths for both polarizations.
    Integrate a full sphere in free space and the upper hemisphere over a
    perfect conductor. Power entering soil would need a separate measurement.
    Heat in dielectric solids is integrated at the same two orders, which
    must then lie from 2 through 128.
    """
    if solution.ground is not None and not isinstance(solution.ground, PerfectGround):
        raise ValueError("power balance requires free space or perfect ground")
    return _wire_power(solution, orders, detach=True)


class _Span(NamedTuple):
    a: tuple[float, float, float]
    b: tuple[float, float, float]
    radius: float


def _spans(solution: Solution):
    """Read physical lengths and orientations independently of numerical span order."""

    def span(a, b, radius):
        return _Span((a.x, a.y, a.z), (b.x, b.y, b.z), radius)

    spans = {
        (name, i): span(a, b, route.radius)
        for name, route in solution.wires.items()
        for i, (a, b) in enumerate(pairwise(route.points))
    }
    source = solution.source
    spans[None, 0] = span(source.minus, source.plus, source.radius)
    return spans


@dataclass(frozen=True, slots=True)
class BoxFlux:
    """Signed real power through a closed exterior surface, in watts."""

    orders: tuple[int, int]
    expected_w: float
    coarse_outward_w: float
    outward_w: float

    @property
    def residual_w(self) -> float:
        return self.outward_w - self.expected_w

    @property
    def quadrature_change_w(self) -> float:
        return self.outward_w - self.coarse_outward_w


@torch.no_grad()
def box_flux(
    solution: Solution,
    *,
    center_m: ArrayLike,
    half_size_m: ArrayLike,
    orders: tuple[int, int] = (12, 18),
) -> BoxFlux:
    """Integrate Re(E × H*)/2 out of an axis-aligned box in free space.

    Give three center coordinates and one or three positive half-lengths.
    Use one scalar frequency, no loads and a box containing either the
    whole drive or none of it. Cut straight wire interiors at right angles,
    clear of edges and joints. Circular conductor apertures are excluded.
    Raise both orders to check quadrature before interpreting a residual.

    The bounding box of each dielectric solid must lie strictly inside the
    box or strictly apart from it. The expected power is the enclosed drive
    minus the heat of the enclosed solids from absorbed_powers_w at its
    default order.
    """
    if solution.ground is not None or solution.loads:
        raise ValueError("box flux requires unloaded wires in free space")
    if solution.frequency_hz.ndim:
        raise ValueError("box flux requires one scalar frequency")
    low, high = _orders(orders)
    center = _real(center_m, "center_m").detach().numpy()
    half = _real(half_size_m, "half_size_m").detach().numpy()
    if center.shape != (3,) or half.shape not in ((), (3,)) or np.any(half <= 0):
        raise ValueError("give three center coordinates and one or three positive half-lengths")
    spans = _spans(solution)
    tiles = tuple(_flux.faces(spans, center, half))
    inside = np.all(np.abs(spans[None, 0].a - center) < half)
    expected = solution.accepted_power_w.item() if inside else 0.0
    enclosed = []
    for name, (lowest, highest) in solution._solid_bounds().items():
        if (lowest > center - half).all() and (highest < center + half).all():
            enclosed.append(name)
        elif not ((highest < center - half) | (lowest > center + half)).any():
            raise ValueError(
                f"the box must completely contain or completely avoid dielectric {name!r}"
            )
    if enclosed:
        # Heat is removed from the field, so it lowers the outward power.
        heat = solution.absorbed_powers_w()
        expected -= sum(heat[name].item() for name in enclosed)
    return BoxFlux(
        (low, high),
        expected,
        _flux.outward(solution, tiles, low),
        _flux.outward(solution, tiles, high),
    )


def _load_keys(solution: Solution):
    """Compare components on frozen physical terminals, independent of cut order."""

    def endpoints(load):
        return tuple(sorted((p.x, p.y, p.z) for p in (load.a, load.b)))

    return sorted(
        (endpoints(load), load.resistance_ohm, load.inductance_h, load.capacitance_f)
        for load in solution.loads
    )


@dataclass(frozen=True, slots=True)
class SurfaceRing:
    """Samples on a wire with center and radius in metres.

    The RMS fields in V/m are the square roots of the angular means of
    squared peak-phasor magnitudes. The signed outward power density in
    W/m² averages the normal component of Re(E × H*) / 2.
    """

    center_m: tuple[float, float, float]
    radius_m: float
    samples: int
    axial_rms_v_per_m: float
    circumferential_rms_v_per_m: float
    mean_outward_w_per_m2: float


def _ring_axes(solution: Solution, wire: str, leg: int, position_m: Scalar):
    spans = _spans(solution)
    if not isinstance(wire, str) or not _integer(leg):
        raise ValueError("provide a wire name and zero-based leg number")
    if (wire, leg) not in spans:
        raise ValueError("unknown wire or leg")
    # A ring on a round conductor would lie on its own source sheet. The voltage
    # span has no name, so every selectable round surface appears in round_orders.
    if wire in dict(solution.mesh.round_orders):
        raise ValueError("a surface ring samples filament wires, not round surfaces")
    span = spans.pop((wire, leg))
    if any(ends == tuple(sorted((span.a, span.b))) for ends, *_ in _load_keys(solution)):
        raise ValueError("choose an unloaded leg for a surface ring")
    step = np.subtract(span.b, span.a)
    length = np.linalg.norm(step)
    position = scalar(position_m).item()
    if not 0 < position < length:
        raise ValueError("position_m must lie strictly inside the leg")
    axis = step / length
    center = span.a + position * axis
    radius = span.radius
    # A ball enclosing the ring must clear every other leg, including adjacent
    # ones at bends, taps and drive boundaries. No numerical cut enters this test.
    for other in spans.values():
        offset = center - other.a
        v = np.subtract(other.b, other.a)
        nearest = offset - v * np.clip((offset @ v) / (v @ v), 0, 1)
        # Match the physical contact test at tangency after coordinate rounding.
        tolerance = 4 * math.ulp(np.max(np.abs((center, other.a, other.b))))
        if np.linalg.norm(nearest) <= radius + other.radius + tolerance:
            raise ValueError("ring needs clearance from other legs and the drive")
    if solution.ground is not None and center[2] <= radius * np.linalg.norm(axis[:2]):
        raise ValueError("the full ring must lie above ground")
    return center, radius, axis


@torch.no_grad()
def surface_ring(
    solution: Solution, *, wire: str, leg: int, position_m: Scalar, samples: int = 32
) -> SurfaceRing:
    """Sample a passive filament wire at one scalar frequency.

    Wires selected in round_orders are rejected, since the ring would lie
    on their current sheet. Filaments beside a round conductor are sampled.
    Measure position in metres from the start of a zero-based leg. Choose
    an interior site where a ball enclosing the ring clears all other legs
    and the drive. Over soil, the full ring must lie above the ground plane.
    """
    if not _integer(samples) or samples < 3:
        raise ValueError("a ring needs at least three angular samples")
    samples = int(samples)
    center, radius, axis = _ring_axes(solution, wire, leg, position_m)
    u = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    u /= np.linalg.norm(u)
    angle = np.arange(samples)[:, None] * (2 * np.pi / samples)
    normal = np.cos(angle) * u + np.sin(angle) * np.cross(axis, u)
    e, h = solution._near_fields(center + radius * normal)

    def rms(component):
        return float(np.sqrt(np.mean(abs(component) ** 2)))

    with np.errstate(over="raise", invalid="raise"):
        axial = e @ axis
        around = (e * np.cross(axis, normal)).sum(-1)
        flux = (np.cross(e, h.conj()).real * normal).sum(-1) / 2
        return SurfaceRing(
            tuple(center.tolist()), radius, samples, rms(axial), rms(around), float(flux.mean())
        )


@dataclass(frozen=True, eq=False, slots=True)
class MeshChange:
    """Signed changes, after minus before, with both drive discretizations recorded.

    Port values in ohms, peak amperes and watts have the frequency shape.
    Both complex rE components in volts and linear gain append the broadcast
    direction shape. Gain change is unavailable when either solution has
    nonpositive accepted power at any sampled frequency. drive_parts counts
    internal pieces in the original active span. Both meshes describe the
    reporting intervals, before any internal subdivision.
    """

    drive_parts: tuple[int, int]
    delta_impedance_ohm: torch.Tensor
    delta_feed_current_a: torch.Tensor
    delta_accepted_power_w: torch.Tensor
    delta_r_e_theta_v: torch.Tensor
    delta_r_e_phi_v: torch.Tensor
    _: KW_ONLY
    delta_gain: torch.Tensor | None = None
    frequency_hz: torch.Tensor | None = None
    azimuth_deg: torch.Tensor | None = None
    elevation_deg: torch.Tensor | None = None
    before_mesh: Mesh | None = None
    after_mesh: Mesh | None = None
    solver: str | None = None
    before_subdivisions: _Subdivisions = 1
    after_subdivisions: _Subdivisions = 1
    delta_load_loss_w: torch.Tensor | None = None


def _drive_parts(solution: Solution) -> int:
    # The voltage span is the last route. Multiple reporting intervals
    # within that span may each have a different number of internal pieces.
    n = solution.mesh.drive_parts
    parts = solution.subdivisions
    return sum(parts[-n:]) if isinstance(parts, tuple) else n * parts


@torch.no_grad()
def mesh_change(
    before: Solution,
    after: Solution,
    *,
    azimuth_deg: ArrayLike | torch.Tensor,
    elevation_deg: ArrayLike | torch.Tensor,
) -> MeshChange:
    """Compare two meshes at the same directions in degrees.

    Named, oriented wire legs, drive span, radii, peak voltage, ground and
    frequencies must agree exactly. Both runs must use the same solver
    and ground model.
    Mapping order and cut counts may differ.
    Azimuth runs from +x toward +y. Elevation is measured from the xy plane.
    """
    if before.solver != after.solver:
        raise ValueError("mesh comparison requires the same solver")
    if before._solid_bounds() or after._solid_bounds():
        # Equal bounds would not establish equal solids or permittivities.
        raise ValueError("mesh comparison does not support dielectric solids")
    hz = before.frequency_hz
    if (
        before.voltage_v != after.voltage_v
        or before.ground != after.ground
        or before.ground_model != after.ground_model
        or _load_keys(before) != _load_keys(after)
        or not torch.equal(hz, after.frequency_hz)
        or _spans(before) != _spans(after)
    ):
        raise ValueError(
            "mesh comparison requires the same layout, drive, loads, ground and frequencies"
        )
    # Both solutions have the same ground, so the same directions are valid.
    az, el = before._directions(azimuth_deg, elevation_deg)
    az, el = az.detach().clone(), el.detach().clone()
    et0, ep0 = before._project(az, el)
    et1, ep1 = after._project(az, el)
    pin0, pin1 = before.accepted_power_w, after.accepted_power_w

    def delta(first, last):
        # no_grad suppresses the backward graph. Also drop forward-mode tangents.
        return _finite((last - first).detach(), "mesh change")

    gain_change = None
    if (pin0 > 0).all() and (pin1 > 0).all():
        gain_change = delta(
            before._gain_from_fields(et0, ep0, pin0),
            after._gain_from_fields(et1, ep1, pin1),
        )

    return MeshChange(
        (_drive_parts(before), _drive_parts(after)),
        delta(before.impedance_ohm, after.impedance_ohm),
        delta(before.feed_current_a, after.feed_current_a),
        delta(pin0, pin1),
        delta(et0, et1),
        delta(ep0, ep1),
        delta_gain=gain_change,
        frequency_hz=hz.detach(),
        azimuth_deg=az,
        elevation_deg=el,
        before_mesh=before.mesh,
        after_mesh=after.mesh,
        solver=before.solver,
        before_subdivisions=before.subdivisions,
        after_subdivisions=after.subdivisions,
        delta_load_loss_w=delta(before.load_loss_w, after.load_loss_w),
    )
