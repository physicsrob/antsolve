"""Uniform cuts on straight wire legs, with a separate active voltage span."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise
import math
from numbers import Integral

import torch

from necneo import Model, Wire
from necneo.kernels import Plan

from .physical import Soil, scalar, validate


@dataclass(frozen=True, slots=True)
class Route:
    """Joint numbers follow point order. A repeated number is a shared point."""

    wire: str | None
    joints: tuple[int, ...]
    counts: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class Segment:
    """Fractional interval on a zero-based leg, oriented in route order."""

    wire: str | None
    leg: int
    start: float
    end: float


@dataclass(frozen=True, slots=True)
class Mesh:
    """Fixed cuts and incidence. The final route (wire=None) runs from minus to plus."""

    routes: tuple[Route, ...]

    def __post_init__(self):
        if not isinstance(self.routes, tuple) or len(self.routes) < 2:
            raise ValueError("a mesh needs wires and one voltage span")
        names = set()
        for i, route in enumerate(self.routes):
            if (
                not isinstance(route, Route)
                or not isinstance(route.joints, tuple)
                or not isinstance(route.counts, tuple)
                or not route.counts
                or len(route.joints) != len(route.counts) + 1
                or any(type(j) is not int or j < 0 for j in route.joints)
            ):
                raise ValueError("invalid joint or leg layout")
            for count in route.counts:
                _count(count)
            if i == len(self.routes) - 1:
                if route.wire is not None or len(route.counts) != 1:
                    raise ValueError("expected a final voltage span")
            elif not isinstance(route.wire, str) or not route.wire or route.wire in names:
                raise ValueError("ordinary wires need unique names")
            names.add(route.wire)

    @property
    def counts(self):
        return {r.wire: r.counts for r in self.routes[:-1]}

    @property
    def drive_parts(self):
        return self.routes[-1].counts[0]

    @property
    def drive_weights(self):
        # The entire drive occupies one uniformly divided straight span.
        return (1.0 / self.drive_parts,) * self.drive_parts

    @property
    def segments(self):
        """One record per segment in Plan order, including the active span."""
        return tuple(
            Segment(route.wire, leg, j / n, (j + 1) / n)
            for route in self.routes
            for leg, n in enumerate(route.counts)
            for j in range(n)
        )


def _topology(wires, source, names):
    """Number points by first occurrence so a new design can rebuild the same joints."""
    points = {}
    joints = {}
    for name in names:
        joints[name] = tuple(points.setdefault(p, len(points)) for p in wires[name].points)
    joints[None] = (points[source.minus], points[source.plus])
    return tuple(points), joints


def _count(n):
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError("leg counts and drive_parts must be positive integers")
    return int(n)


def _cuts(distance, limit):
    ratio = distance / limit
    if not math.isfinite(ratio):
        raise ValueError("unrepresentable number of wire segments")
    # Translated copies of a run can straddle the same integer by an ulp.
    nearest = round(ratio)
    if nearest and abs(ratio - nearest) <= 4 * math.ulp(ratio):
        return nearest
    return max(1, math.ceil(ratio))


def mesh_for(wires, source, *, max_length_m=None, counts=None, drive_parts=1):
    """Choose cuts once from an initial maximum length or exact counts per named leg.

    The initial mapping fixes route order. Explicit counts let different routes
    share fractional cuts. The maximum applies only to the ordinary wire legs.
    """
    validate(wires, source)
    if (max_length_m is None) == (counts is None):
        raise ValueError("choose exactly one of max_length_m and counts")
    points, joints = _topology(wires, source, wires)
    if counts is None:
        limit = scalar(max_length_m).detach().item()
        if limit <= 0:
            raise ValueError("max_length_m must be positive")
        xyz = [p.xyz().detach().tolist() for p in points]
        counts = {
            name: tuple(_cuts(math.dist(xyz[a], xyz[b]), limit) for a, b in pairwise(joints[name]))
            for name in wires
        }
    elif not isinstance(counts, Mapping) or counts.keys() != wires.keys():
        raise ValueError("counts must cover exactly the named wires")

    routes = []
    for name in wires:
        parts = counts[name]
        if not isinstance(parts, tuple) or len(parts) != len(joints[name]) - 1:
            raise ValueError(f"{name} needs a tuple with one count per leg")
        routes.append(Route(name, joints[name], tuple(_count(n) for n in parts)))
    routes.append(Route(None, joints[None], (_count(drive_parts),)))
    return Mesh(tuple(routes))


def _frequencies(value):
    if isinstance(value, torch.Tensor) and value.ndim:
        if (
            value.ndim != 1
            or not value.numel()
            or value.device.type != "cpu"
            or value.is_complex()
            or value.dtype == torch.bool
        ):
            raise ValueError("frequency_hz needs a nonempty real vector on CPU")
        return value.to(dtype=torch.float64)
    return scalar(value)


def compile_mesh(wires, source, *, mesh, ground, frequency_hz):
    """Bind live geometry to fixed cuts. Only the Model snapshot uses detached values."""
    if not isinstance(mesh, Mesh):
        raise ValueError("expected a mesh from mesh_for")
    if ground is not None and not isinstance(ground, Soil):
        raise ValueError("ground must be Soil or None")
    drive_radius = validate(wires, source)
    names = mesh.counts.keys()
    if names != wires.keys():
        raise ValueError("wire names changed, rebuild the mesh")
    points, joints = _topology(wires, source, names)
    if any(joints[r.wire] != r.joints for r in mesh.routes):
        raise ValueError("wire topology or terminal polarity changed, rebuild the mesh")

    hz = _frequencies(frequency_hz)
    xyz = [p.xyz() for p in points]
    coords = [tuple(v.detach().tolist()) for v in xyz]
    spans, starts, ends, radii = [], [], [], []
    for route in mesh.routes:
        radius = drive_radius if route.wire is None else scalar(wires[route.wire].radius)
        for (a, b), n in zip(pairwise(route.joints), route.counts, strict=True):
            if ground is not None:
                # Vertical extent of a cylindrical cross section.
                start, end = coords[a], coords[b]
                horizontal = math.dist(start[:2], end[:2])
                drop = radius.detach().item() * horizontal / math.dist(start, end)
                if min(start[2], end[2]) <= drop:
                    raise ValueError("wires and voltage span must clear the ground")
            spans.append(Wire(len(spans) + 1, n, coords[a], coords[b], radius.detach().item()))
            starts.append(xyz[a])
            ends.append(xyz[b])
            radii.append(radius)
    sources = tuple(
        (spans[-1].tag, i, weight * source.peak_v) for i, weight in enumerate(mesh.drive_weights, 1)
    )
    options = {}
    if ground is not None:
        options = dict(ground=0, soil=(ground.epsilon_r, ground.conductivity_s_per_m))
    mhz = hz.detach().flatten()[0].item() / 1e6
    plan = Plan(Model(tuple(spans), sources, mhz, ge=0, **options))
    g = plan.geometry(
        starts=torch.stack(starts),
        ends=torch.stack(ends),
        radii=torch.stack(radii),
        frequency_hz=hz,
    )
    return plan, g
