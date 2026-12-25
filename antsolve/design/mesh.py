"""Uniform cuts on straight wire legs, with a separate active voltage span."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import pairwise
import math
from numbers import Integral

import torch

from ..kernels import Geometry, Plan
from ..kernels.domain import MAX_ROUND_ORDER, corner_joints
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

    round_orders pairs a wire name with the highest angular order m of its
    full circular surface. Unlisted wires carry sinusoidal filament currents.
    Order 0 is an approximation that keeps only the net axial current. It
    omits the uniform hoop current that circulates around the wire, which
    a magnetic field along the axis induces. Power balance does not reveal
    the omission. Orders from 1 keep that hoop current and add variation
    around the wire through harmonic m. For a conductor skew to or offset
    from its neighbours start at 1. Then raise the order and refine the
    cuts until the result you need settles. No fixed order suits every
    layout.

    Wires connected through shared points, including the voltage span, are
    either all round at one order or all sinusoidal, and each round group
    is a single open unbranched chain. Round legs are cut finer toward open
    tips: quadratically on the leg that ends at a tip, and from both tips on
    a lone leg with an even count. A lone leg with an odd count and the
    voltage span keep uniform cuts.

    round_factor records subdivision of round legs. Their counts are
    multiples of it. The grading applies to count / round_factor parent
    segments, each then split into round_factor equal parts. It is 1 on
    a mesh without round wires.
    """

    routes: tuple[Route, ...]
    # Chosen only when building a mesh. Moving an antenna across an
    # angular threshold must never change its fixed numerical layout.
    corner_joints: tuple[int, ...] | None = None
    round_orders: tuple[tuple[str, int], ...] = ()
    round_factor: int = 1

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
        object.__setattr__(self, "round_orders", _orders(self.round_orders, self.counts))
        factor = _count(self.round_factor) if self.round_orders else 1
        object.__setattr__(self, "round_factor", factor)
        if any(n % factor for name, _ in self.round_orders for n in self.counts[name]):
            raise ValueError("round leg counts must be multiples of round_factor")
        self._round_chains()

    def _round_chains(self) -> tuple[tuple[int, tuple[int, ...]], ...]:
        """Each round chain as (order, signed one-based leg numbers from tip to tip).

        Legs are numbered in _legs order. A negative number marks a leg
        traversed against its route. Every chain runs along its
        lowest-numbered leg, and chains are ordered by that leg.
        """
        orders = dict(self.round_orders)
        if not orders:
            return ()
        legs = tuple(self._legs())
        root: dict[int, int] = {}

        def find(j: int) -> int:
            while (up := root.setdefault(j, j)) != j:
                j = up
            return j

        for _, (a, b), _ in legs:
            root[find(a)] = find(b)
        groups: dict[int, list[int]] = {}
        for i, (_, (a, _), _) in enumerate(legs):
            groups.setdefault(find(a), []).append(i)

        chains = []
        for group in groups.values():
            found = {orders.get(legs[i][0]) for i in group if legs[i][0] is not None}
            if found <= {None}:
                continue
            if None in found:
                raise ValueError("connected wires must be all round or all sinusoidal")
            if len(found) > 1:
                raise ValueError("connected round wires need the same angular order")
            at: dict[int, list[int]] = {}
            for i in group:
                for j in legs[i][1]:
                    at.setdefault(j, []).append(i)
            if any(len(meeting) > 2 for meeting in at.values()):
                raise ValueError("round wires cannot branch")
            tips = [j for j, meeting in at.items() if len(meeting) == 1]
            if len(tips) != 2:
                raise ValueError("round wires cannot form a closed loop")
            joint, chain = tips[0], []
            while len(chain) < len(group):
                i = next(i for i in at[joint] if not chain or i != abs(chain[-1]) - 1)
                a, b = legs[i][1]
                chain.append(i + 1 if a == joint else -(i + 1))
                joint = b if a == joint else a
            if -(group[0] + 1) in chain:
                chain = [-i for i in reversed(chain)]
            chains.append((found.pop(), tuple(chain)))
        return tuple(chains)

    def _fractions(self) -> tuple[tuple[float, ...], ...]:
        """Increasing cut fractions from 0 to 1 on each leg, in _legs order."""
        legs = tuple(self._legs())
        tips = [[False, False] for _ in legs]
        for _, chain in self._round_chains():
            first, last = chain[0], chain[-1]
            tips[abs(first) - 1][first < 0] = True
            tips[abs(last) - 1][last > 0] = True
        orders, factor = dict(self.round_orders), self.round_factor
        return tuple(
            _split(_graded(n // factor, *open_ends), factor)
            if name in orders
            else _graded(n, False, False)
            for (name, _, n), open_ends in zip(legs, tips, strict=True)
        )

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
        Every existing cut stays in place, including graded cuts on round legs.
        """
        wires, drive = _count(wire_factor), _count(drive_factor)
        routes = []
        for route in self.routes:
            factor = drive if route.wire is None else wires
            counts = tuple(n * factor for n in route.counts)
            routes.append(Route(route.wire, route.joints, counts))
        return Mesh(
            tuple(routes), self.corner_joints, self.round_orders, self.round_factor * wires
        )

    @property
    def drive_weights(self) -> tuple[float, ...]:
        """Equal fractions of the total voltage in minus-to-plus segment order."""
        return (1.0 / self.drive_parts,) * self.drive_parts

    @property
    def segments(self) -> tuple[Segment, ...]:
        """One fractional interval per segment in solve order, including the active span."""
        cuts = iter(self._fractions())
        return tuple(
            Segment(route.wire, leg, start, end)
            for route in self.routes
            for leg in range(len(route.counts))
            for start, end in pairwise(next(cuts))
        )


def _orders(orders: object, names: Mapping[str, object]) -> tuple[tuple[str, int], ...]:
    """Validated (name, order) pairs in route order."""
    if not isinstance(orders, tuple):
        raise ValueError("round_orders must be a tuple of (name, order) pairs")
    if not orders:
        return ()
    found: dict[str, int] = {}
    for pair in orders:
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ValueError("round_orders must be a tuple of (name, order) pairs")
        name, m = pair
        if not isinstance(name, str) or name not in names:
            raise ValueError("round_orders must name ordinary wires")
        if name in found:
            raise ValueError(f"{name} has more than one angular order")
        if isinstance(m, bool) or not isinstance(m, Integral) or not 0 <= m <= MAX_ROUND_ORDER:
            raise ValueError(f"angular orders must be integers from 0 to {MAX_ROUND_ORDER}")
        found[name] = int(m)
    return tuple((name, found[name]) for name in names if name in found)


def _graded(n: int, start: bool, end: bool) -> tuple[float, ...]:
    """Cut fractions on one leg, quadratically finer toward each open end.

    These match Path.line with grading 2 from an open start and -2 toward
    an open end. With both ends open an even count is two graded halves
    and an odd count stays uniform.
    """
    x = tuple(j / n for j in range(n + 1))
    if start and end:
        if n % 2:
            return x
        return tuple(2 * t * t if t <= 0.5 else 1 - 2 * (1 - t) ** 2 for t in x)
    if start:
        return tuple(t * t for t in x)
    if end:
        return tuple(1 - (1 - t) ** 2 for t in x)
    return x


def _split(cuts: tuple[float, ...], factor: int) -> tuple[float, ...]:
    """Divide each interval into equal parts, keeping every existing cut."""
    if factor == 1:
        return cuts
    inner = (a + (b - a) * k / factor for a, b in pairwise(cuts) for k in range(factor))
    return (*inner, cuts[-1])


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
    round_orders: Mapping[str, int] | None = None,
) -> Mesh:
    """Choose cuts from an initial length limit or exact counts per named leg.

    Supply exactly one of max_length_m and counts. The length limit applies
    to ordinary wires at their initial dimensions. Explicit counts give one
    positive integer per leg in point order. The drive has its own count.

    round_orders maps a wire name to the highest angular order m >= 0 of
    its full circular surface. Other wires stay sinusoidal. Order 0 keeps
    only the net axial current and omits the uniform hoop current that
    orders from 1 include. See Mesh for a starting order, a convergence
    check, the grouping rules and the graded cuts on round legs. Under a length
    limit every leg of a round wire gets the count for half that limit.
    Its longest graded segment is under twice the uniform one, so this
    conservative choice keeps all of them within max_length_m.

    The initial mapping fixes wire order. Reuse the mesh to preserve joints,
    terminal order and fractional cuts while moving the points.
    """
    if (max_length_m is None) == (counts is None):
        raise ValueError("choose exactly one of max_length_m and counts")
    if round_orders is not None and not isinstance(round_orders, Mapping):
        raise ValueError("round_orders must map wire names to angular orders")
    return _initial_mesh(_layout(wires, source), max_length_m, counts, drive_parts, round_orders)


def _initial_mesh(
    layout: _Layout,
    max_length_m: Scalar | None,
    counts: Mapping[str, tuple[int, ...]] | None,
    drive_parts: int,
    round_orders: Mapping[str, int] | None = None,
) -> Mesh:
    joints = layout.joints
    names = tuple(name for name in joints if name is not None)
    if max_length_m is not None:
        limit = scalar(max_length_m).detach().item()
        if limit <= 0:
            raise ValueError("max_length_m must be positive")
        xyz = layout.coords
        # A graded segment is shorter than twice the uniform one.
        graded = round_orders or {}
        counts = {
            name: tuple(
                _cuts((2 if name in graded else 1) * math.dist(xyz[a], xyz[b]), limit)
                for a, b in pairwise(joints[name])
            )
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
    orders = tuple(round_orders.items()) if round_orders else ()
    return Mesh(tuple(routes), corner_joints(layout.coords, ends), orders)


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
    if mesh.round_orders:
        raise ValueError("compile_mesh supports sinusoidal wires only, not round_orders")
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
