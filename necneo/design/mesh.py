"""Uniform cuts on straight wire legs, with a separate active voltage span."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise
import math
from numbers import Integral

import torch

from ..kernels import Geometry, Plan
from ..kernels.domain import corner_joints
from ..model import Model, Wire as ModelWire

from .physical import Scalar, Soil, Voltage, Wire, _Layout, _layout, scalar


@dataclass(frozen=True, slots=True)
class Route:
    """Joint numbers in point order and one segment count per consecutive pair."""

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
    """Fixed cuts and joint incidence for reuse with compatible physical layouts.

    Use mesh_for to number joints by first occurrence. A repeated number is a
    shared point. The final route (wire=None) runs from minus to plus.
    """

    routes: tuple[Route, ...]
    # Chosen only when building a mesh. Moving an antenna across an
    # angular threshold must never change its fixed numerical layout.
    corner_joints: tuple[int, ...] | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.routes, tuple) or len(self.routes) < 2:
            raise ValueError("a mesh needs wires and one voltage span")
        names, joints, routes = set(), set(), []
        for i, route in enumerate(self.routes):
            if (
                not isinstance(route, Route)
                or not isinstance(route.joints, tuple)
                or not isinstance(route.counts, tuple)
                or not route.counts
                or len(route.joints) != len(route.counts) + 1
                or any(type(j) is not int or j < 0 for j in route.joints)
                or any(a == b for a, b in pairwise(route.joints))
            ):
                raise ValueError("invalid joint or leg layout")
            if i == len(self.routes) - 1:
                if route.wire is not None or len(route.counts) != 1:
                    raise ValueError("expected a final voltage span")
                if not joints.issuperset(route.joints):
                    raise ValueError("the voltage span must join two existing points")
            elif not isinstance(route.wire, str) or not route.wire or route.wire in names:
                raise ValueError("ordinary wires need unique names")
            names.add(route.wire)
            joints.update(route.joints)
            # Keep fixed-width integer scalars out of sums in the numerical model.
            counts = tuple(_count(n) for n in route.counts)
            routes.append(Route(route.wire, route.joints, counts))
        if self.corner_joints is not None and (
            not isinstance(self.corner_joints, tuple)
            or any(type(j) is not int or j not in joints for j in self.corner_joints)
            or len(set(self.corner_joints)) != len(self.corner_joints)
        ):
            raise ValueError("invalid corner joints")
        object.__setattr__(self, "routes", tuple(routes))

    @property
    def counts(self) -> dict[str, tuple[int, ...]]:
        """A fresh mapping of ordinary wire names to per-leg segment counts."""
        return {r.wire: r.counts for r in self.routes if r.wire is not None}

    @property
    def drive_parts(self) -> int:
        """Number of segments in the active span."""
        return self.routes[-1].counts[0]

    @property
    def segment_count(self) -> int:
        """Total count, including the active span, without materializing the cuts."""
        return sum(sum(route.counts) for route in self.routes)

    def _legs(self):
        """Iterate oriented joint pairs and counts in the solver's input order."""
        for route in self.routes:
            for ends, count in zip(pairwise(route.joints), route.counts, strict=True):
                yield route.wire, ends, count

    def subdivide(self, *, wire_factor: int = 1, drive_factor: int = 1) -> "Mesh":
        """Split each ordinary and driven segment into the specified equal parts.

        The two factors multiply the current counts. This preserves wire order,
        joint incidence and drive orientation. No geometry or solve is needed.
        """
        wires, drive = _count(wire_factor), _count(drive_factor)
        routes = []
        for route in self.routes:
            factor = drive if route.wire is None else wires
            counts = tuple(n * factor for n in route.counts)
            routes.append(Route(route.wire, route.joints, counts))
        return Mesh(tuple(routes), self.corner_joints)

    @property
    def drive_weights(self) -> tuple[float, ...]:
        """Equal fractions of the total voltage in minus-to-plus segment order."""
        return (1.0 / self.drive_parts,) * self.drive_parts

    @property
    def segments(self) -> tuple[Segment, ...]:
        """One fractional interval per segment in solve order, including the active span."""
        return tuple(
            Segment(route.wire, leg, j / n, (j + 1) / n)
            for route in self.routes
            for leg, n in enumerate(route.counts)
            for j in range(n)
        )


def _count(n: int) -> int:
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError(
            "leg counts, drive_parts and subdivision factors must be positive integers"
        )
    return int(n)


def _cuts(distance: float, limit: float) -> int:
    ratio = distance / limit
    if not math.isfinite(ratio):
        raise ValueError("unrepresentable number of wire segments")
    # Translated copies of a run can straddle the same integer by an ulp.
    nearest = round(ratio)
    if nearest and abs(ratio - nearest) <= 4 * math.ulp(ratio):
        return nearest
    return max(1, math.ceil(ratio))


def mesh_for(
    wires: Mapping[str, Wire],
    source: Voltage,
    *,
    max_length_m: Scalar | None = None,
    counts: Mapping[str, tuple[int, ...]] | None = None,
    drive_parts: int = 1,
) -> Mesh:
    """Choose uniform cuts from an initial length limit or exact counts per named leg.

    Supply exactly one of max_length_m and counts. The length limit applies
    to ordinary wires at their initial dimensions. Explicit counts give one
    positive integer per leg in point order. The drive has its own count.

    The initial mapping fixes wire order. Reuse the mesh to preserve joints,
    terminal order and fractional cuts while moving the points.
    """
    if (max_length_m is None) == (counts is None):
        raise ValueError("choose exactly one of max_length_m and counts")
    return _initial_mesh(_layout(wires, source), max_length_m, counts, drive_parts)


def _initial_mesh(
    layout: _Layout,
    max_length_m: Scalar | None,
    counts: Mapping[str, tuple[int, ...]] | None,
    drive_parts: int,
) -> Mesh:
    joints = layout.joints
    names = tuple(name for name in joints if name is not None)
    if max_length_m is not None:
        limit = scalar(max_length_m).detach().item()
        if limit <= 0:
            raise ValueError("max_length_m must be positive")
        xyz = layout.coords
        counts = {
            name: tuple(_cuts(math.dist(xyz[a], xyz[b]), limit) for a, b in pairwise(joints[name]))
            for name in names
        }
    elif not isinstance(counts, Mapping) or counts.keys() != set(names):
        raise ValueError("counts must cover exactly the named wires")

    routes = []
    for name in names:
        parts = counts[name]
        if not isinstance(parts, tuple) or len(parts) != len(joints[name]) - 1:
            raise ValueError(f"{name} needs a tuple with one count per leg")
        routes.append(Route(name, joints[name], parts))
    routes.append(Route(None, joints[None], (drive_parts,)))
    ends = (edge for route in routes for edge in pairwise(route.joints))
    return Mesh(tuple(routes), corner_joints(layout.coords, ends))


def _frequencies(value: Scalar) -> torch.Tensor:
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


def compile_mesh(
    wires: Mapping[str, Wire],
    source: Voltage,
    *,
    mesh: Mesh,
    ground: Soil | None,
    frequency_hz: Scalar,
) -> tuple[Plan, Geometry]:
    """Low-level plan and geometry pair for the original wire experiments."""
    layout = _layout_for_mesh(wires, source, mesh)
    return _compile(layout, mesh, ground, _frequencies(frequency_hz))


def _layout_for_mesh(wires: Mapping[str, Wire], source: Voltage, mesh: Mesh) -> _Layout:
    """Validate a new geometry in the original route order."""
    if not isinstance(mesh, Mesh):
        raise ValueError("expected a mesh from mesh_for")
    names = mesh.counts.keys()
    if not isinstance(wires, Mapping) or names != wires.keys():
        raise ValueError("wire names changed, rebuild the mesh")
    layout = _layout({name: wires[name] for name in names}, source)
    if any(layout.joints[r.wire] != r.joints for r in mesh.routes):
        raise ValueError("wire topology or terminal polarity changed, rebuild the mesh")
    return layout


def _check_clearance(layout: _Layout) -> None:
    """The entire metal must clear the plane, including the voltage span."""
    for name, route in layout.joints.items():
        for a, b in pairwise(route):
            # Form the direction cosine first so horizontal legs use
            # exactly one radius even at tangency.
            start, end = layout.coords[a], layout.coords[b]
            horizontal = math.dist(start[:2], end[:2])
            drop = layout.radius_m[name] * (horizontal / math.dist(start, end))
            if min(start[2], end[2]) <= drop:
                raise ValueError("wires and voltage span must clear the ground")


def _compile(
    layout: _Layout, mesh: Mesh, ground: Soil | None, hz: torch.Tensor
) -> tuple[Plan, Geometry]:
    """Translate the validated routes and their cuts to the shared numerical model."""
    if ground is not None:
        if not isinstance(ground, Soil):
            raise ValueError("ground must be Soil or None")
        _check_clearance(layout)
    xyz = layout.xyz
    coords = layout.coords
    spans, starts, ends, radii = [], [], [], []
    for name, (a, b), n in mesh._legs():
        spans.append(ModelWire(len(spans) + 1, n, coords[a], coords[b], layout.radius_m[name]))
        starts.append(xyz[a])
        ends.append(xyz[b])
        radii.append(layout.radii[name])
    sources = tuple(
        (spans[-1].tag, i, weight * layout.peak_v) for i, weight in enumerate(mesh.drive_weights, 1)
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
