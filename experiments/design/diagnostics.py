"""Optional observations of a bound design solution. No solves or mesh edits."""

from dataclasses import dataclass
from numbers import Integral

import numpy as np
import torch

from necneo.kernels import fields

from .physical import scalar
from .solver import Solution


@dataclass(frozen=True, eq=False)
class PowerBalance:
    orders: tuple[int, int]
    accepted_w: torch.Tensor
    coarse_far_w: torch.Tensor
    far_w: torch.Tensor

    @property
    def residual_w(self):
        """Positive for excess radiation at the higher order."""
        return self.far_w - self.accepted_w

    @property
    def quadrature_change_w(self):
        return self.far_w - self.coarse_far_w


def _integer(value):
    return isinstance(value, Integral) and not isinstance(value, bool)


def _far_power(solution, n):
    # Integrate in cos(theta) and azimuth, retaining any leading frequency axis.
    u, weights = np.polynomial.legendre.leggauss(n)
    deg = solution._plan.profile.radians_per_degree
    et, ep = solution.far_field(
        azimuth_deg=np.arange(2 * n) * (np.pi / n) / deg,
        elevation_deg=90 - np.arccos(u[:, None]) / deg,
    )
    intensity = (et.abs().square() + ep.abs().square()) / (2 * solution._plan.profile.eta)
    return (intensity.sum(-1) @ torch.from_numpy(weights)) * (np.pi / n)


@torch.no_grad()
def power_balance(solution: Solution, *, orders=(12, 24)) -> PowerBalance:
    """Full-sphere power at two quadrature orders for unloaded PEC wires in free space."""
    if solution.ground is not None or solution._plan.m.loads:
        raise ValueError("power balance requires unloaded wires in free space")
    low, high = orders
    if not (_integer(low) and _integer(high) and 0 < low < high):
        raise ValueError("provide two increasing positive integer orders")
    return PowerBalance(
        (low, high),
        solution.accepted_power_w,
        _far_power(solution, low),
        _far_power(solution, high),
    )


def _spans(solution):
    # compile_mesh snapshots one oriented span per physical leg, including the drive.
    keys = ((r.wire, i) for r in solution.mesh.routes for i in range(len(r.counts)))
    return dict(zip(keys, solution._plan.m.wires, strict=True))


@dataclass(frozen=True)
class SurfaceRing:
    center_m: tuple[float, float, float]
    radius_m: float
    samples: int
    axial_rms_v_per_m: float
    circumferential_rms_v_per_m: float
    mean_outward_w_per_m2: float


def _ring_axes(solution, wire, leg, position_m):
    spans = _spans(solution)
    if not isinstance(wire, str) or not _integer(leg):
        raise ValueError("provide a wire name and zero-based leg number")
    if (wire, leg) not in spans:
        raise ValueError("unknown wire or leg")
    span = spans.pop((wire, leg))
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
        if np.linalg.norm(nearest) <= radius + other.radius:
            raise ValueError("ring needs clearance from other legs and the drive")
    if solution.ground is not None and center[2] <= radius * np.linalg.norm(axis[:2]):
        raise ValueError("the full ring must lie above ground")
    return center, radius, axis


@torch.no_grad()
def surface_ring(solution: Solution, *, wire, leg, position_m, samples=32) -> SurfaceRing:
    """Sample a passive cylinder at a distance in metres from a zero-based leg's start."""
    if solution.frequency_hz.ndim:
        raise ValueError("near fields require one scalar frequency")
    if not _integer(samples) or samples < 3:
        raise ValueError("a ring needs at least three angular samples")
    center, radius, axis = _ring_axes(solution, wire, leg, position_m)
    u = np.cross(axis, np.eye(3)[np.argmin(abs(axis))])
    u /= np.linalg.norm(u)
    angle = np.arange(samples)[:, None] * (2 * np.pi / samples)
    normal = np.cos(angle) * u + np.sin(angle) * np.cross(axis, u)
    e, h = fields(solution._geometry, solution._abc, center + radius * normal, plan=solution._plan)
    if not np.isfinite(e).all() or not np.isfinite(h).all():
        raise ArithmeticError("nonfinite fields on the wire surface")
    axial = e @ axis
    around = (e * np.cross(axis, normal)).sum(-1)
    flux = (np.cross(e, h.conj()).real * normal).sum(-1) / 2

    def rms(component):
        return float(np.sqrt(np.mean(abs(component) ** 2)))

    return SurfaceRing(
        tuple(center.tolist()), radius, samples, rms(axial), rms(around), float(flux.mean())
    )


@dataclass(frozen=True, eq=False)
class MeshChange:
    """Signed changes, after minus before, with both drive discretizations recorded."""

    drive_parts: tuple[int, int]
    delta_impedance_ohm: torch.Tensor
    delta_feed_current_a: torch.Tensor
    delta_accepted_power_w: torch.Tensor
    delta_r_e_theta_v: torch.Tensor
    delta_r_e_phi_v: torch.Tensor


def _layout(solution):
    return {key: (w.a, w.b, w.radius) for key, w in _spans(solution).items()}


@torch.no_grad()
def mesh_change(before: Solution, after: Solution, *, azimuth_deg, elevation_deg) -> MeshChange:
    """Compare the same physical problem at the same frequencies and directions."""
    if (
        before.voltage_v != after.voltage_v
        or before.ground != after.ground
        or not torch.equal(before.frequency_hz, after.frequency_hz)
        or _layout(before) != _layout(after)
    ):
        raise ValueError("mesh comparison requires the same layout, drive, ground and frequencies")
    angles = dict(azimuth_deg=azimuth_deg, elevation_deg=elevation_deg)
    et0, ep0 = before.far_field(**angles)
    et1, ep1 = after.far_field(**angles)
    return MeshChange(
        (before.mesh.drive_parts, after.mesh.drive_parts),
        after.impedance_ohm - before.impedance_ohm,
        after.feed_current_a - before.feed_current_a,
        after.accepted_power_w - before.accepted_power_w,
        et1 - et0,
        ep1 - ep0,
    )
