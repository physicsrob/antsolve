"""Bound wire solutions for the design experiment. The NEC interpreter stays separate."""

from dataclasses import dataclass

import numpy as np
import torch

from necneo.kernels import NEC2, Geometry, Plan

from .mesh import Mesh, compile_mesh, mesh_for
from .physical import Soil


def _real(value, name):
    """Preserve tensor inputs, including scalar autograd, without assuming default dtype."""
    if isinstance(value, torch.Tensor):
        if value.is_complex() or value.dtype == torch.bool or value.device.type != "cpu":
            raise ValueError(f"{name} must be real on CPU")
        out = value.to(dtype=torch.float64)
    elif isinstance(value, (list, tuple)):
        if not value:
            raise ValueError(f"{name} must be nonempty")
        try:
            out = torch.stack([_real(v, name) for v in value])
        except RuntimeError as exc:
            raise ValueError(f"{name} needs a rectangular array") from exc
    else:
        array = np.asarray(value)
        if array.dtype.kind not in "fiu":
            raise ValueError(f"{name} must be real")
        out = torch.tensor(array.copy(), dtype=torch.float64, device="cpu")
    if not out.numel() or not torch.isfinite(out).all():
        raise ValueError(f"{name} must contain finite values")
    return out


def _finite(value, name):
    if not torch.isfinite(value).all():
        raise ArithmeticError(f"nonfinite {name}")
    return value


@dataclass(frozen=True, eq=False, repr=False, slots=True)
class Solution:
    """A drive, mesh, geometry and current expansion from the same solve.

    Each port value has the input frequency shape. Observations append the
    broadcast angle shape, even when the counts of frequencies and angles match.
    """

    _mesh: Mesh
    _peak_v: complex
    _hz: torch.Tensor
    _plan: Plan
    _geometry: Geometry
    _abc: tuple[torch.Tensor, ...]

    @property
    def mesh(self):
        return self._mesh

    @property
    def ground(self):
        return None if self._plan.ground == -1 else Soil(*self._plan.m.soil)

    @property
    def voltage_v(self):
        # Retain the specified total. Summing rounded child voltages could
        # make identical drives on two meshes appear different.
        return self._peak_v

    @property
    def frequency_hz(self):
        return self._hz.clone()

    @property
    def feed_current_a(self):
        """Peak terminal current, power conjugate to the applied voltage."""
        a, _, c = self._abc
        currents = (a + c)[..., self._plan.feeds]
        return (currents * currents.new_tensor(self.mesh.drive_weights)).sum(-1)

    @property
    def impedance_ohm(self):
        return _finite(self.voltage_v / self.feed_current_a, "impedance")

    @property
    def accepted_power_w(self):
        """Signed, time-averaged port power for the actual drive."""
        watts = 0.5 * (self.voltage_v * self.feed_current_a.conj()).real
        return _finite(watts, "accepted power")

    def far_field(self, *, azimuth_deg, elevation_deg):
        """Complex rE_theta, rE_phi in volts. Azimuth from +x toward +y."""
        try:
            az, el = torch.broadcast_tensors(
                _real(azimuth_deg, "azimuth_deg"), _real(elevation_deg, "elevation_deg")
            )
        except RuntimeError as exc:
            raise ValueError("incompatible azimuth and elevation shapes") from exc
        lower = -90 if self.ground is None else 0
        if ((el < lower) | (el > 90)).any():
            raise ValueError(f"expected elevations in [{lower}, 90] degrees")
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

    def gain(self, *, azimuth_deg, elevation_deg):
        """Linear power gain, referred to positive total accepted power."""
        pin = self.accepted_power_w
        if (pin <= 0).any():
            raise ValueError("gain needs finite positive accepted power")
        et, ep = self.far_field(azimuth_deg=azimuth_deg, elevation_deg=elevation_deg)
        profile = self._plan.profile
        watts = (et.abs().square() + ep.abs().square()) / (2 * profile.eta)
        gain = 2 * profile.two_pi * watts / pin.reshape(pin.shape + (1,) * (watts.ndim - pin.ndim))
        return _finite(gain, "gain")


def solve(wires, source, *, frequency_hz, ground=None, mesh=None, max_length_m=None):
    """Solve one physical layout in free space or over homogeneous GN 0 soil.

    Without a mesh the initial ordinary leg limit defaults to 1/40 of the
    shortest wavelength. Reuse solution.mesh for continuously varying geometry.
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
    return Solution(mesh, complex(source.peak_v), hz, plan, g, abc)
