"""Physical wire routes in metres. Share a Point object to make a joint."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import combinations, pairwise
import math
from numbers import Real

import numpy as np
import torch

Scalar = float | torch.Tensor


def scalar(value: Scalar) -> torch.Tensor:
    """Convert a finite real scalar to CPU double without breaking autograd."""
    if isinstance(value, torch.Tensor):
        if (
            value.device.type != "cpu"
            or value.ndim
            or value.is_complex()
            or value.dtype == torch.bool
        ):
            raise ValueError("expected a real scalar CPU tensor")
        result = value.to(dtype=torch.float64)
    elif isinstance(value, Real) and not isinstance(value, bool):
        result = torch.tensor(float(value), dtype=torch.float64, device="cpu")
    else:
        raise ValueError("expected a real scalar")
    if not math.isfinite(result.detach().item()):
        raise ValueError("expected a finite scalar")
    return result


@dataclass(frozen=True, eq=False)
class Point:
    x: Scalar
    y: Scalar
    z: Scalar

    def xyz(self) -> torch.Tensor:
        return torch.stack((scalar(self.x), scalar(self.y), scalar(self.z)))


@dataclass(frozen=True)
class Wire:
    points: tuple[Point, ...]
    radius: Scalar


def wire(*points: Point, radius: Scalar) -> Wire:
    """One continuous conductor, oriented in the order of its points."""
    return Wire(points, radius)


@dataclass(frozen=True)
class Voltage:
    """Peak voltage rise along the active straight span from minus to plus.

    Omit radius for equal fixed radii or a single shared radius parameter.
    """

    minus: Point
    plus: Point
    peak_v: float | complex = 1.0
    radius: Scalar | None = None


@dataclass(frozen=True)
class Soil:
    epsilon_r: float
    conductivity_s_per_m: float

    def __post_init__(self):
        for value in (self.epsilon_r, self.conductivity_s_per_m):
            if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
                raise ValueError("soil parameters must be finite real numbers")
        if self.epsilon_r <= 0 or self.conductivity_s_per_m < 0:
            raise ValueError(
                "soil needs positive relative permittivity and nonnegative conductivity"
            )
        if self.epsilon_r == 1 and self.conductivity_s_per_m == 0:
            raise ValueError("use ground=None for free space")


def _radius(value):
    radius = scalar(value)
    if radius.detach().item() <= 0:
        raise ValueError("wire and drive radii must be positive")
    return radius


def _drive_radius(adjoining):
    # Equal values from independent parameters do not define a unique derivative.
    first = adjoining[0]
    radius = _radius(first)
    for value in adjoining[1:]:
        if value is first:
            continue
        other = _radius(value)
        if radius.requires_grad or other.requires_grad or radius.item() != other.item():
            raise ValueError("ambiguous adjoining radii, specify the voltage span radius")
    return radius


def _distance(a, b, c, d):
    """Minimum distance between two closed straight segments."""

    def to_segment(p, q, v):
        t = np.clip((p - q) @ v / (v @ v), 0.0, 1.0)
        return np.linalg.norm((p - q) - t * v)

    u, v = b - a, d - c
    normal = np.cross(u, v)
    denom = normal @ normal
    if denom > 0:
        # The shortest common perpendicular can fall inside both segments.
        t = np.cross(c - a, v) @ normal / denom
        s = np.cross(c - a, u) @ normal / denom
        if 0 <= t <= 1 and 0 <= s <= 1:
            return abs((c - a) @ normal) / math.sqrt(denom)
    return min(to_segment(a, c, v), to_segment(b, c, v), to_segment(c, a, u), to_segment(d, a, u))


def _contacts(legs, xyz):
    for (name, a, b, r), (other, c, d, s) in combinations(legs, 2):
        joint = {a, b} & {c, d}
        if joint:
            # An acute joint can bury the whole shorter leg. Project its
            # outer end onto the longer leg, allowing contact at the joint.
            p = next(iter(joint))
            u = xyz[b if a is p else a] - xyz[p]
            v = xyz[d if c is p else c] - xyz[p]
            if u @ v > 0 and np.linalg.norm(np.cross(u, v)) <= (r + s) * max(
                np.linalg.norm(u), np.linalg.norm(v)
            ):
                raise ValueError(f"overlap between {name} and {other}")
            continue
        # Allow for the rounding of translated coordinates at tangency.
        endpoints = xyz[a], xyz[b], xyz[c], xyz[d]
        tolerance = 4 * math.ulp(np.max(np.abs(endpoints)))
        if _distance(*endpoints) <= r + s + tolerance:
            raise ValueError(
                f"unintended contact between {name} and {other}, share a Point to join"
            )


def validate(wires: Mapping[str, Wire], source: Voltage) -> torch.Tensor:
    """Check the current geometry before meshing. Return the live drive radius."""
    if not isinstance(wires, Mapping) or not wires or not isinstance(source, Voltage):
        raise ValueError("expected named wires and one Voltage source")
    if not isinstance(source.minus, Point) or not isinstance(source.plus, Point):
        raise ValueError("voltage terminals must be Points")
    v = source.peak_v
    if (
        isinstance(v, bool)
        or not isinstance(v, (int, float, complex))
        or not v
        or not math.isfinite(v.real)
        or not math.isfinite(v.imag)
    ):
        raise ValueError("peak_v must be a finite nonzero real or complex number")
    xyz, legs, adjoining = {}, [], []

    def add(name, a, b, radius):
        for point in (a, b):
            if not isinstance(point, Point):
                raise ValueError(f"{name} needs Point endpoints")
            if point not in xyz:
                xyz[point] = point.xyz().detach().numpy()
        length = np.linalg.norm(xyz[b] - xyz[a])
        if not math.isfinite(length) or length <= 0:
            raise ValueError(f"collapsed or nonfinite leg on {name}")
        legs.append((name, a, b, radius))

    for name, route in wires.items():
        if not isinstance(name, str) or not name or not isinstance(route, Wire):
            raise ValueError("expected nonempty wire names mapped to Wire objects")
        if not isinstance(route.points, tuple) or len(route.points) < 2:
            raise ValueError(f"{name} needs at least two points")
        radius = _radius(route.radius).detach().item()
        for a, b in pairwise(route.points):
            add(name, a, b, radius)
        if source.minus in route.points or source.plus in route.points:
            adjoining.append(route.radius)

    if source.minus not in xyz or source.plus not in xyz:
        raise ValueError("both voltage terminals must share a Point with a wire")
    drive = _drive_radius(adjoining) if source.radius is None else _radius(source.radius)
    add("voltage span", source.minus, source.plus, drive.detach().item())
    _contacts(legs, xyz)
    return drive
