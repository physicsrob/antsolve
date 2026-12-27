"""Physical wire routes in metres. Share a Point object to make a joint."""

import cmath
from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise
import math
from numbers import Complex, Real

import numpy as np
import torch

Scalar = float | torch.Tensor


def _real(value: float, name: str = "scalar") -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"expected a real {name}")
    try:
        result = float(value)
    except OverflowError as exc:
        raise ValueError(f"expected a finite {name}") from exc
    if not math.isfinite(result):
        raise ValueError(f"expected a finite {name}")
    return result


def scalar(value: Scalar) -> torch.Tensor:
    """Convert a finite real scalar to CPU double without breaking autograd."""
    if not isinstance(value, torch.Tensor):
        return torch.tensor(_real(value), dtype=torch.float64, device="cpu")
    if value.device.type != "cpu" or value.ndim or value.is_complex() or value.dtype == torch.bool:
        raise ValueError("expected a real scalar CPU tensor")
    result = value.to(dtype=torch.float64)
    if not math.isfinite(result.detach().item()):
        raise ValueError("expected a finite scalar")
    return result


@dataclass(frozen=True, eq=False, slots=True)
class Point:
    """A location in metres. Reuse this object at every wire or terminal in a joint.

    Each coordinate can be a real number or a scalar CPU tensor. Sharing a
    coordinate tensor between separate points lets them move together.
    """

    x: Scalar
    y: Scalar
    z: Scalar

    def xyz(self) -> torch.Tensor:
        """Return the three coordinates as a differentiable CPU float64 vector."""
        return torch.stack((scalar(self.x), scalar(self.y), scalar(self.z)))


@dataclass(frozen=True, slots=True)
class Wire:
    """A continuous round conductor with straight legs and a uniform radius in metres."""

    points: tuple[Point, ...]
    radius: Scalar


def wire(*points: Point, radius: Scalar) -> Wire:
    """Connect two or more points in order. Include a point at each bend or tap."""
    return Wire(points, radius)


@dataclass(frozen=True, slots=True)
class Voltage:
    """Peak voltage rise along the active straight span from minus to plus.

    Both terminals must be points on the wires. The span carries the specified
    real or complex peak voltage in volts. Omit its radius in metres for equal
    fixed adjoining radii or a single shared radius parameter.
    """

    minus: Point
    plus: Point
    peak_v: float | complex = 1.0
    radius: Scalar | None = None


@dataclass(frozen=True, slots=True)
class PerfectGround:
    """A perfectly conducting plane at z = 0."""


@dataclass(frozen=True, slots=True)
class SeriesLoad:
    """One passive series impedance between two existing endpoints.

    A zero component value omits that component. The complete load belongs
    to the span between the endpoints, independently of numerical cuts.
    """

    a: Point
    b: Point
    resistance_ohm: float = 0.0
    inductance_h: float = 0.0
    capacitance_f: float = 0.0

    def __post_init__(self) -> None:
        if not isinstance(self.a, Point) or not isinstance(self.b, Point) or self.a is self.b:
            raise ValueError("a series load needs two distinct Points")
        for name in ("resistance_ohm", "inductance_h", "capacitance_f"):
            value = _real(getattr(self, name), name)
            if value < 0:
                raise ValueError(f"{name} must be nonnegative")
            object.__setattr__(self, name, value)


@dataclass(frozen=True, slots=True)
class Soil:
    """A homogeneous half-space with relative permittivity and conductivity in S/m."""

    epsilon_r: float
    conductivity_s_per_m: float

    def __post_init__(self) -> None:
        # NumPy scalar arithmetic with a complex tensor can lose the imaginary
        # part of the reflection coefficient. Keep both parameters in Python.
        eps = _real(self.epsilon_r, "soil permittivity")
        sigma = _real(self.conductivity_s_per_m, "soil conductivity")
        object.__setattr__(self, "epsilon_r", eps)
        object.__setattr__(self, "conductivity_s_per_m", sigma)
        if self.epsilon_r <= 0 or self.conductivity_s_per_m < 0:
            raise ValueError(
                "soil needs positive relative permittivity and nonnegative conductivity"
            )
        if self.epsilon_r == 1 and self.conductivity_s_per_m == 0:
            raise ValueError("use ground=None for free space")


def _radius(value: Scalar) -> torch.Tensor:
    radius = scalar(value)
    if radius.detach().item() <= 0:
        raise ValueError("wire and drive radii must be positive")
    return radius


def _live_radius(value: Scalar) -> bool:
    # Check the original input. Casting under no_grad can lose requires_grad,
    # and inference mode hides an existing forward-mode tangent.
    if not isinstance(value, torch.Tensor):
        return False
    with torch.inference_mode(False):
        return (
            value.requires_grad or torch.autograd.forward_ad.unpack_dual(value).tangent is not None
        )


def _drive_radius(adjoining: list[tuple[Scalar, torch.Tensor]]) -> torch.Tensor:
    # Equal values from independent parameters do not define a unique derivative.
    first, radius = adjoining[0]
    for value, other in adjoining[1:]:
        if value is first:
            continue
        if _live_radius(first) or _live_radius(value) or radius.item() != other.item():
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
    for name, a, b, _ in legs:
        length = np.linalg.norm(xyz[b] - xyz[a])
        if not math.isfinite(length) or length <= 0:
            raise ValueError(f"collapsed or nonfinite leg on {name}")
    # Screen: grow the box around each leg by its radius plus 64 ulp of its
    # largest coordinate. A gap between two boxes along an axis is a lower
    # bound on the distance, so only legs with overlapping boxes can touch.
    # Two legs sharing a Point always remain. An infinite box hides nothing.
    ends = xyz[[leg[1:3] for leg in legs]]
    with np.errstate(over="ignore"):
        pad = [r for *_, r in legs] + 64 * np.spacing(np.abs(ends).max(axis=(1, 2)))
        lo, hi = ends.min(axis=1) - pad[:, None], ends.max(axis=1) + pad[:, None]

    def near(i):
        apart = (lo[i + 1 :] > hi[i]) | (lo[i] > hi[i + 1 :])
        return (i + 1 + np.flatnonzero(~apart.any(axis=1))).tolist()

    pairs = ((legs[i], legs[j]) for i in range(len(legs)) for j in near(i))
    for (name, a, b, r), (other, c, d, s) in pairs:
        # Allow for the rounding of translated coordinates at tangency.
        endpoints = xyz[a], xyz[b], xyz[c], xyz[d]
        clearance = r + s + 4 * math.ulp(np.max(np.abs(endpoints)))
        joint = {a, b} & {c, d}
        if joint:
            # An acute joint can bury the whole shorter leg. Project its
            # outer end onto the longer leg, allowing contact at the joint.
            p = next(iter(joint))
            u = xyz[b if a == p else a] - xyz[p]
            v = xyz[d if c == p else c] - xyz[p]
            if u @ v > 0 and np.linalg.norm(np.cross(u, v)) <= clearance * max(
                np.linalg.norm(u), np.linalg.norm(v)
            ):
                raise ValueError(f"overlap between {name} and {other}")
            continue
        if _distance(*endpoints) <= clearance:
            raise ValueError(
                f"unintended contact between {name} and {other}, share a Point to join"
            )


@dataclass(frozen=True, eq=False, slots=True)
class _Layout:
    """Live tensors for the solve and the corresponding dimensions in metres."""

    xyz: tuple[torch.Tensor, ...]
    coords: tuple[tuple[float, float, float], ...]
    joints: dict[str | None, tuple[int, ...]]
    radii: dict[str | None, torch.Tensor]
    radius_m: dict[str | None, float]
    peak_v: complex

    def snapshot(self) -> tuple[dict[str, Wire], Voltage]:
        """Freeze the physical joints before any conversion to numerical spans."""
        points = tuple(Point(*p) for p in self.coords)
        wires = {
            name: Wire(tuple(points[j] for j in route), self.radius_m[name])
            for name, route in self.joints.items()
            if name is not None
        }
        minus, plus = self.joints[None]
        return wires, Voltage(points[minus], points[plus], self.peak_v, self.radius_m[None])


def _coordinates(point: torch.Tensor) -> tuple[float, float, float]:
    # A torch.func transform may wrap a normal point in a tensor with no
    # accessible storage. Snapshot the primal scalars, keeping point live.
    x, y, z = point.detach().unbind()
    return x.item(), y.item(), z.item()


def _layout(wires: Mapping[str, Wire], source: Voltage) -> _Layout:
    if not isinstance(wires, Mapping) or not wires or not isinstance(source, Voltage):
        raise ValueError("expected named wires and one Voltage source")
    if not isinstance(source.minus, Point) or not isinstance(source.plus, Point):
        raise ValueError("voltage terminals must be Points")
    if isinstance(source.peak_v, bool) or not isinstance(source.peak_v, Complex):
        raise ValueError("peak_v must be a real or complex number")
    try:
        peak_v = complex(source.peak_v)
    except OverflowError as exc:
        raise ValueError("peak_v must be finite") from exc
    if not peak_v or not cmath.isfinite(peak_v):
        raise ValueError("peak_v must be a finite nonzero real or complex number")
    xyz, numbers, adjoining = [], {}, []
    joints: dict[str | None, tuple[int, ...]] = {}
    radii: dict[str | None, torch.Tensor] = {}
    terminals = id(source.minus), id(source.plus)

    for name, route in wires.items():
        if not isinstance(name, str) or not name or not isinstance(route, Wire):
            raise ValueError("expected nonempty wire names mapped to Wire objects")
        if not isinstance(route.points, tuple) or len(route.points) < 2:
            raise ValueError(f"{name} needs at least two points")
        # Joint identity holds even for Point subclasses with value equality.
        for point in route.points:
            if not isinstance(point, Point):
                raise ValueError(f"{name} needs Point endpoints")
            if id(point) not in numbers:
                numbers[id(point)] = len(xyz)
                xyz.append(point.xyz())
        joints[name] = tuple(numbers[id(p)] for p in route.points)
        radii[name] = _radius(route.radius)
        if any(id(p) in terminals for p in route.points):
            adjoining.append((route.radius, radii[name]))

    if any(t not in numbers for t in terminals):
        raise ValueError("both voltage terminals must share a Point with a wire")
    joints[None] = tuple(numbers[t] for t in terminals)
    radii[None] = _drive_radius(adjoining) if source.radius is None else _radius(source.radius)
    coords = tuple(_coordinates(p) for p in xyz)
    radius_m = {name: radius.detach().item() for name, radius in radii.items()}
    legs = [
        (name or "voltage span", a, b, radius_m[name])
        for name, route in joints.items()
        for a, b in pairwise(route)
    ]
    _contacts(legs, np.asarray(coords))
    return _Layout(tuple(xyz), coords, joints, radii, radius_m, peak_v)


def validate(wires: Mapping[str, Wire], source: Voltage) -> torch.Tensor:
    """Check the current geometry before meshing. Return the live drive radius."""
    return _layout(wires, source).radii[None]
