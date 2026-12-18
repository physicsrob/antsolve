"""Differentiable wire solutions bound to their geometry, drive and mesh."""

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
import torch

from ..kernels import NEC2, Geometry, Plan
from .mesh import Mesh, compile_mesh, mesh_for
from .physical import Point, Scalar, Soil, Voltage, Wire

_RealInput = ArrayLike | torch.Tensor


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


def _finite(value: torch.Tensor, name: str) -> torch.Tensor:
    if not torch.isfinite(value).all():
        raise ArithmeticError(f"nonfinite {name}")
    return value


def _snapshot(mesh: Mesh, plan: Plan, peak_v: complex) -> tuple[dict[str, Wire], Voltage]:
    """Recreate the physical layout from the bound spans, sharing each joint once."""
    spans = iter(plan.m.wires)
    points = {}
    wires = {}
    for route in mesh.routes[:-1]:
        legs = [next(spans) for _ in route.counts]
        coords = [legs[0].a, *(leg.b for leg in legs)]
        for joint, xyz in zip(route.joints, coords, strict=True):
            if joint not in points:
                points[joint] = Point(*xyz)
        wires[route.wire] = Wire(tuple(points[j] for j in route.joints), legs[0].radius)
    minus, plus = mesh.routes[-1].joints
    # Preserve the specified total. Rounded child voltages may sum to another value.
    return wires, Voltage(points[minus], points[plus], peak_v, next(spans).radius)


@dataclass(frozen=True, eq=False, repr=False, slots=True)
class Solution:
    """A drive, mesh, geometry and current expansion from the same solve.

    Each port value has the input frequency shape. Observations append the
    broadcast angle shape, even when the counts of frequencies and angles match.
    """

    _mesh: Mesh
    _wires: dict[str, Wire]
    _source: Voltage
    _hz: torch.Tensor
    _plan: Plan
    _geometry: Geometry
    _abc: tuple[torch.Tensor, ...]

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
    def ground(self) -> Soil | None:
        """Homogeneous reflection-coefficient ground, or None for free space."""
        return None if self._plan.ground == -1 else Soil(*self._plan.m.soil)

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
        a, _, c = self._abc
        return _finite(a + c, "segment currents")

    @property
    def feed_current_a(self) -> torch.Tensor:
        """Peak terminal current in amperes, power conjugate to the applied voltage."""
        currents = self.segment_currents_a[..., self._plan.feeds]
        total = (currents * currents.new_tensor(self.mesh.drive_weights)).sum(-1)
        return _finite(total, "feed current")

    @property
    def impedance_ohm(self) -> torch.Tensor:
        """Complex voltage divided by the effective feed current, in ohms."""
        return _finite(self.voltage_v / self.feed_current_a, "impedance")

    @property
    def accepted_power_w(self) -> torch.Tensor:
        """Signed, time-averaged port power for the actual drive."""
        watts = 0.5 * (self.voltage_v * self.feed_current_a.conj()).real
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
        deg = self._plan.profile.radians_per_degree
        theta = (90 - el.reshape(-1)) * deg
        phi = az.reshape(-1) * deg
        # Flatten directions only. Keep frequency as a separate batch dimension.
        block = max(1, min(512, 262144 // (self._hz.numel() * self._plan.n)))
        et, ep = [], []
        for t, p in zip(theta.split(block), phi.split(block), strict=True):
            a, b = self._plan.field(self._geometry, self._abc, t, p)
            et.append(a)
            ep.append(b)
        shape = self._hz.shape + az.shape
        return (
            _finite(torch.cat(et, -1).reshape(shape), "theta field"),
            _finite(torch.cat(ep, -1).reshape(shape), "phi field"),
        )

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
        profile = self._plan.profile
        watts = (et.abs().square() + ep.abs().square()) / (2 * profile.eta)
        gain = 2 * profile.two_pi * watts / pin.reshape(pin.shape + (1,) * (watts.ndim - pin.ndim))
        return _finite(gain, "gain")


def solve(
    wires: Mapping[str, Wire],
    source: Voltage,
    *,
    frequency_hz: _RealInput,
    ground: Soil | None = None,
    mesh: Mesh | None = None,
    max_length_m: Scalar | None = None,
) -> Solution:
    """Solve one physical layout in free space or over homogeneous GN 0 soil.

    Supply a positive scalar or vector in Hz. Without a mesh the initial
    ordinary leg limit defaults to 1/40 of the shortest wavelength in the
    call. Supply max_length_m to choose a different initial limit in metres.
    An explicit mesh keeps the original cuts through changes of dimensions.
    Discrete cut choices are outside autograd. No refinement runs here.
    """
    hz = _real(frequency_hz, "frequency_hz").clone()
    if hz.ndim > 1 or (hz <= 0).any():
        raise ValueError("frequency_hz needs a positive scalar or vector")
    if mesh is None:
        if max_length_m is None:
            max_length_m = NEC2.speed_mhz * 1e6 / (40 * hz.detach().max().item())
        mesh = mesh_for(wires, source, max_length_m=max_length_m)
    elif max_length_m is not None:
        raise ValueError("choose a fixed mesh or an initial maximum length")
    plan, g = compile_mesh(wires, source, mesh=mesh, ground=ground, frequency_hz=hz)
    abc = tuple(plan.solve(g)[-1])
    if not all(torch.isfinite(v).all() for v in abc):
        raise ArithmeticError("nonfinite wire currents")
    snapshot, drive = _snapshot(mesh, plan, complex(source.peak_v))
    return Solution(mesh, snapshot, drive, hz, plan, g, abc)
