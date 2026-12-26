"""Differentiable wire solutions bound to their geometry, drive and mesh."""

from collections.abc import Mapping
from dataclasses import dataclass
from numbers import Integral
from typing import Literal, Protocol

import numpy as np
from numpy.typing import ArrayLike
import torch

from ..kernels import NEC2, Geometry, Plan, Profile, exterior, fields
from ..kernels.angular import power_order as _automatic_order
from ._power import _finite, integrated_power
from .mesh import Mesh, _compile, _initial_mesh, _layout_for_mesh
from .physical import PerfectGround, Scalar, SeriesLoad, Soil, Voltage, Wire, _Layout, _layout

_RealInput = ArrayLike | torch.Tensor
_Subdivisions = int | tuple[int, ...]
_GroundModel = Literal["reflection", "sommerfeld"]


def _real(value: _RealInput, name: str) -> torch.Tensor:
    """Preserve tensor inputs, including scalar autograd, without assuming default dtype."""
    if isinstance(value, torch.Tensor):
        if (
            value.is_complex()
            or value.dtype == torch.bool
            or value.device.type != "cpu"
            or value.layout != torch.strided
            or value.is_quantized
        ):
            raise ValueError(f"{name} must be real and dense on CPU")
        out = value.to(dtype=torch.float64)
    elif isinstance(value, (list, tuple)):
        if not value:
            raise ValueError(f"{name} must be nonempty")
        try:
            out = torch.stack([_real(v, name) for v in value])
        except RuntimeError as exc:
            raise ValueError(f"{name} needs a rectangular array") from exc
    else:
        if np.ma.is_masked(value):
            raise ValueError(f"{name} must not contain masked values")
        array = np.asarray(value)
        if array.dtype.kind not in "fiu":
            raise ValueError(f"{name} must be real")
        # Also handle reverse slices and arrays in non-native byte order.
        out = torch.from_numpy(array.astype(np.float64, copy=True))
    if not out.numel() or not torch.isfinite(out).all():
        raise ValueError(f"{name} must contain finite values")
    return out


class _Fields(Protocol):
    """Project the *bound* response without revealing its numerical representation."""

    @property
    def batch_size(self) -> int:
        """Maximum paired directions in one field request."""
        ...

    def far_field(
        self, theta_rad: torch.Tensor, phi_rad: torch.Tensor
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Complex rE components in volts with frequency axes before directions."""
        ...

    def exterior_fields(self, points_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Free-space E and H for local flux measurements."""
        ...

    def near_fields(self, points_m: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Cartesian E in V/m and H in A/m at a single frequency."""
        ...


@dataclass(frozen=True, eq=False, slots=True)
class _NEC2Fields:
    plan: Plan
    geometry: Geometry
    abc: tuple[torch.Tensor, ...]

    @property
    def batch_size(self) -> int:
        return max(1, min(512, 262144 // self.geometry.length.numel()))

    def far_field(self, theta_rad, phi_rad):
        return self.plan.field(self.geometry, self.abc, theta_rad, phi_rad)

    def exterior_fields(self, points_m):
        return exterior.fields(self.geometry, self.abc, points_m)

    def near_fields(self, points_m):
        return fields(self.geometry, self.abc, points_m, plan=self.plan)


@dataclass(frozen=True, eq=False, repr=False, slots=True)
class Solution:
    """Physical measurements bound to one geometry, excitation and solve.

    Each port value has the input frequency shape. Observations append the
    broadcast angle shape, even when the counts of frequencies and angles match.
    """

    _mesh: Mesh
    _wires: dict[str, Wire]
    _source: Voltage
    _ground: Soil | PerfectGround | None
    _hz: torch.Tensor
    _feed: torch.Tensor
    _currents: torch.Tensor
    _fields: _Fields
    _profile: Profile
    _solver: str
    _subdivisions: _Subdivisions
    _loads: tuple[SeriesLoad, ...] = ()
    _load_loss_w: torch.Tensor | None = None
    _ground_model: _GroundModel | None = None

    @property
    def solver(self) -> str:
        """Numerical method that produced every measurement on this solution."""
        return self._solver

    @property
    def subdivisions(self) -> _Subdivisions:
        """Internal pieces per reporting interval, uniform or in mesh.segments order."""
        return self._subdivisions

    @property
    def has_loads(self) -> bool:
        """Whether the antenna contains wire loads."""
        return bool(self._loads)

    @property
    def loads(self) -> tuple[SeriesLoad, ...]:
        """Fixed load values with the same point identities as the solved wires."""
        return self._loads

    @property
    def load_loss_w(self) -> torch.Tensor:
        """Signed average power in lumped loads at each frequency, in watts."""
        if self._load_loss_w is None:
            if self.has_loads:
                raise ValueError("loaded solution is missing its dissipated power")
            # A sum over no loads gives zero with the same graph and frequency axes.
            return self._currents.real[..., :0].sum(-1)
        return self._load_loss_w.clone()

    @property
    def wave_impedance_ohm(self) -> float:
        """Free-space wave impedance used for the field normalization."""
        return self._profile.eta

    @property
    def radians_per_degree(self) -> float:
        """Angle conversion used when sampling fields."""
        return self._profile.radians_per_degree

    @property
    def mesh(self) -> Mesh:
        """Cuts used for this solve, reusable with the same named and oriented routes."""
        return self._mesh

    @property
    def wires(self) -> dict[str, Wire]:
        """Physical wires in metres at solve time, detached from trainable inputs."""
        return self._wires.copy()

    @property
    def source(self) -> Voltage:
        """Peak voltage and resolved radius at the terminals shared with wires."""
        return self._source

    @property
    def ground(self) -> Soil | PerfectGround | None:
        """Homogeneous soil, a perfect conductor or None for free space."""
        return self._ground

    @property
    def ground_model(self) -> _GroundModel | None:
        """The selected soil calculation, or None in free space and over a perfect plane."""
        return self._ground_model

    @property
    def voltage_v(self) -> complex:
        """Total peak voltage rise in volts, from the minus to the plus terminal."""
        return complex(self._source.peak_v)

    @property
    def frequency_hz(self) -> torch.Tensor:
        """Scalar or vector of frequencies in Hz, as a CPU double tensor."""
        return self._hz.clone()

    @property
    def segment_currents_a(self) -> torch.Tensor:
        """Complex peak current at each segment center, oriented in route order.

        The last dimension follows mesh.segments, including the voltage span.
        """
        return self._currents.clone()

    @property
    def feed_current_a(self) -> torch.Tensor:
        """Peak terminal current in amperes, power conjugate to the applied voltage."""
        return self._feed.clone()

    @property
    def impedance_ohm(self) -> torch.Tensor:
        """Complex voltage divided by the effective feed current, in ohms."""
        return _finite(self.voltage_v / self._feed, "impedance")

    @property
    def accepted_power_w(self) -> torch.Tensor:
        """Signed, time-averaged port power for the actual drive."""
        watts = 0.5 * (self.voltage_v * self._feed.conj()).real
        return _finite(watts, "accepted power")

    def far_field(
        self, *, azimuth_deg: _RealInput, elevation_deg: _RealInput
    ) -> tuple[torch.Tensor, torch.Tensor]:
        """Complex rE_theta and rE_phi in volts for broadcast directions.

        Azimuth runs from +x toward +y. Elevation above the xy plane lies
        in [-90, 90] degrees in free space or [0, 90] over soil.
        """
        return self._project(*self._directions(azimuth_deg, elevation_deg))

    def _directions(
        self, azimuth_deg: _RealInput, elevation_deg: _RealInput
    ) -> tuple[torch.Tensor, torch.Tensor]:
        try:
            az, el = torch.broadcast_tensors(
                _real(azimuth_deg, "azimuth_deg"), _real(elevation_deg, "elevation_deg")
            )
        except RuntimeError as exc:
            raise ValueError("incompatible azimuth and elevation shapes") from exc
        lower = -90 if self.ground is None else 0
        if ((el < lower) | (el > 90)).any():
            raise ValueError(f"expected elevations in [{lower}, 90] degrees")
        return az, el

    def _project(self, az: torch.Tensor, el: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        deg = self.radians_per_degree
        theta = (90 - el.reshape(-1)) * deg
        phi = az.reshape(-1) * deg
        # Flatten directions only. Keep frequency as a separate batch dimension.
        block = self._fields.batch_size
        et, ep = [], []
        for t, p in zip(theta.split(block), phi.split(block), strict=True):
            a, b = self._fields.far_field(t, p)
            for v in (a, b):
                if (
                    v.shape != self._hz.shape + t.shape
                    or v.dtype != torch.complex128
                    or v.device.type != "cpu"
                ):
                    raise ValueError("expected a complex128 field per frequency and direction")
            et.append(a)
            ep.append(b)
        shape = self._hz.shape + az.shape
        return (
            _finite(torch.cat(et, -1).reshape(shape), "theta field"),
            _finite(torch.cat(ep, -1).reshape(shape), "phi field"),
        )

    def _near_fields(
        self, points_m: np.ndarray, *, exterior=False
    ) -> tuple[np.ndarray, np.ndarray]:
        if self._hz.ndim:
            raise ValueError("near fields require one scalar frequency")
        project = self._fields.exterior_fields if exterior else self._fields.near_fields
        e, h = project(points_m)
        for component in (e, h):
            if component.shape != points_m.shape or component.dtype != np.complex128:
                raise ValueError("expected a complex128 field vector per observation point")
            if not np.isfinite(component).all():
                raise ArithmeticError("nonfinite near field")
        return e, h

    def gain(self, *, azimuth_deg: _RealInput, elevation_deg: _RealInput) -> torch.Tensor:
        """Linear total gain for far_field directions, relative to positive accepted power."""
        pin = self.accepted_power_w
        if (pin <= 0).any():
            raise ValueError("gain needs finite positive accepted power")
        et, ep = self.far_field(azimuth_deg=azimuth_deg, elevation_deg=elevation_deg)
        return self._gain_from_fields(et, ep, pin)

    def _gain_from_fields(
        self, et: torch.Tensor, ep: torch.Tensor, pin: torch.Tensor
    ) -> torch.Tensor:
        watts = (et.abs().square() + ep.abs().square()) / (2 * self.wave_impedance_ohm)
        pin = pin.reshape(pin.shape + (1,) * (watts.ndim - pin.ndim))
        return _finite(2 * self._profile.two_pi * watts / pin, "gain")

    def _kd(self, diagonal: float) -> float:
        wavelength = self._profile.wavelength(self._hz.detach().max().item() / 1e6)
        return self._profile.two_pi * float(diagonal) / wavelength

    def _power_kd(self) -> float:
        """Electrical diameter from the solved geometry at the highest frequency."""
        boxes = list(self._solid_bounds().values())
        source = self._source
        routes = [(route.points, route.radius) for route in self._wires.values()]
        routes.append(((source.minus, source.plus), source.radius))
        for points, radius in routes:
            xyz = np.array([(p.x, p.y, p.z) for p in points], dtype=float)
            boxes.append((xyz.min(0) - radius, xyz.max(0) + radius))
        lower, upper = zip(*boxes, strict=True)
        top = np.max(upper, axis=0)
        extent = top - np.min(lower, axis=0)
        if isinstance(self.ground, PerfectGround):
            extent[2] = 2 * top[2]  # Include the image below the plane.
        return self._kd(np.linalg.norm(extent))

    def _heat_order(self, order: int | None) -> int | None:
        order = _power_order(order)
        boxes = self._solid_bounds()
        if not boxes:
            return None
        if order is not None:
            return order
        # Each heat integral uses only that solid's own scattered field.
        diagonal = max(np.linalg.norm(hi - lo) for lo, hi in boxes.values())
        return _automatic_order(self._kd(diagonal))

    def radiated_power_w(self, order: int | None = None) -> torch.Tensor:
        """Time-averaged power leaving the antenna in free space, in watts per frequency.

        Integrate the coherent far field of all currents over the full sphere
        with order Gauss–Legendre nodes in cos(theta) and 2 * order equally
        spaced azimuths. Gradients with respect to live dimensions are kept.
        The default order starts at 16 and grows with electrical size.
        Give a fixed order to check convergence or keep the grid constant.
        """
        order = _power_order(order)
        if self.ground is not None:
            raise ValueError("radiated power requires free space")
        if order is None:
            order = _automatic_order(self._power_kd())
        deg = self.radians_per_degree

        def project(theta_rad, phi_rad):
            return self.far_field(azimuth_deg=phi_rad / deg, elevation_deg=90 - theta_rad / deg)

        return integrated_power(project, order, self.wave_impedance_ohm, upper=False, detach=False)

    def absorbed_power_w(self, order: int | None = None) -> torch.Tensor:
        """Total time-averaged heat in dielectric solids, in watts per frequency.

        The result is zero without solids. Power in lumped series loads is
        reported separately by load_loss_w and is not included. The order
        sets the angular rule for each solid's own scattered power, as in
        radiated_power_w. The default follows the largest solid diagonal.
        """
        order = self._heat_order(order)
        absorbed = getattr(self._fields, "absorbed_power_w", None)
        if absorbed is None or order is None:
            # A sum over no solids gives zero with the same graph and frequency axes.
            return self._currents.real[..., :0].sum(-1)
        watts = absorbed(order)
        if (
            not isinstance(watts, torch.Tensor)
            or watts.shape != self._hz.shape
            or watts.dtype != torch.float64
        ):
            raise ValueError("expected float64 absorbed power per frequency")
        return _finite(watts, "absorbed power")

    def absorbed_powers_w(self, order: int | None = None) -> dict[str, torch.Tensor]:
        """Time-averaged heat in each dielectric solid by name, in watts per frequency.

        The names follow the mapping order of the dielectrics. The result
        is empty without solids. The values sum to absorbed_power_w at the
        same order. Both defaults follow the largest solid diagonal.
        """
        order = self._heat_order(order)
        absorbed = getattr(self._fields, "absorbed_powers_w", None)
        if absorbed is None or order is None:
            return {}
        powers = dict(absorbed(order))
        for watts in powers.values():
            if (
                not isinstance(watts, torch.Tensor)
                or watts.shape != self._hz.shape
                or watts.dtype != torch.float64
            ):
                raise ValueError("expected float64 absorbed power per frequency")
            _finite(watts, "absorbed power")
        return powers

    def _solid_bounds(self) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """Fixed lowest and highest corner in metres of each named dielectric solid."""
        bounds = getattr(self._fields, "solid_bounds_m", None)
        return {} if bounds is None else bounds()


def _power_order(order: object) -> int | None:
    if order is None:
        return None
    if isinstance(order, bool) or not isinstance(order, Integral) or not 2 <= order <= 128:
        raise ValueError("power quadrature needs an integer order from 2 through 128")
    # Convert before doubling an order supplied as a narrow NumPy integer.
    return int(order)


def _inputs(
    wires: Mapping[str, Wire],
    source: Voltage,
    *,
    frequency_hz: _RealInput,
    mesh: Mesh | None,
    max_length_m: Scalar | None,
) -> tuple[_Layout, Mesh, torch.Tensor]:
    """Bind each physical joint once and preserve the selected mesh on both methods."""
    hz = _real(frequency_hz, "frequency_hz").clone()
    if hz.ndim > 1 or (hz <= 0).any():
        raise ValueError("frequency_hz needs a positive scalar or vector")
    if mesh is None:
        if max_length_m is None:
            max_length_m = NEC2.speed_mhz * 1e6 / (40 * hz.detach().max().item())
        layout = _layout(wires, source)
        mesh = _initial_mesh(layout, max_length_m, counts=None, drive_parts=1)
    else:
        if max_length_m is not None:
            raise ValueError("choose a fixed mesh or an initial maximum length")
        layout = _layout_for_mesh(wires, source, mesh)
    return layout, mesh, hz


def _nec2(
    layout: _Layout,
    mesh: Mesh,
    hz: torch.Tensor,
    *,
    ground: Soil | None,
    subdivisions: _Subdivisions,
) -> Solution:
    """Run the batched historical calculation on an already bound layout."""
    if isinstance(subdivisions, tuple):
        if len(subdivisions) != mesh.segment_count:
            raise ValueError("subdivisions needs one count per input interval")
        original = all(count == 1 for count in subdivisions)
    else:
        original = subdivisions == 1
    if not original:
        raise ValueError("the historical calculation requires the original cuts")
    plan, g = _compile(layout, mesh, ground, hz)
    snapshot, drive = layout.snapshot()
    abc = tuple(plan.solve(g)[-1])
    if not all(torch.isfinite(v).all() for v in abc):
        raise ArithmeticError("nonfinite wire currents")
    currents = _finite(abc[0] + abc[2], "segment currents")
    pieces = currents[..., plan.feeds]
    feed = _finite((pieces * pieces.new_tensor(mesh.drive_weights)).sum(-1), "feed current")
    return Solution(
        mesh,
        snapshot,
        drive,
        ground,
        hz,
        feed,
        currents,
        _NEC2Fields(plan, g, abc),
        _profile=plan.profile,
        _solver="nec2",
        _ground_model="reflection" if ground is not None else None,
        _subdivisions=subdivisions,
    )
