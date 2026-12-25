"""Circular tubes along tangent paths, with independent angular currents.

Positions and lengths are in metres. A positive current crosses each ring
in the direction of increasing arclength. The azimuthal basis is ordered
1, cos(phi), sin(phi), ..., cos(m phi), sin(m phi).

For unit tangent t, outward radial n and w = t cross n, a tube of radius
a carries surface current J = (t I/a + w H/h)/(2 pi), where h = 1 - a
times the projection of centerline curvature on n. Integrating I over
azimuth and dividing by 2 pi gives the net axial current in amperes.
"""

from dataclasses import dataclass
from math import hypot, pi
from numbers import Integral

import numpy as np
import torch

from ...kernels.domain import MAX_ROUND_ORDER
from . import _round_contact, mesh
from .types import Currents, Port

_MAX_PANELS = 32768
_EPS = np.finfo(float).eps


def _number(x, name):
    a = mesh.coordinates(x, name=name)
    if a.ndim or a <= 0:
        raise ValueError(f"{name} must be a positive scalar")
    return a.item()


def _count(n, name, low=1, high=_MAX_PANELS):
    if isinstance(n, bool) or not isinstance(n, Integral) or not low <= n <= high:
        raise ValueError(f"{name} must be an integer from {low} to {high}")
    return int(n)


def _point(x, name):
    p = mesh.coordinates(x, name=name)
    if p.shape != (3,):
        raise ValueError(f"{name} must have three Cartesian components")
    return p.copy()


def _unit(x, name):
    p = _point(x, name)
    norm = hypot(*p)
    if not 0 < norm < np.inf:
        raise ValueError(f"invalid {name}")
    return p / norm


def _axes(origin, tangent, e1, e2, curvature, x):
    """Parallel transport through distance x on a line or a circle."""
    angle = np.linalg.norm(curvature, axis=-1) * x
    sine = (x * np.sinc(angle / pi))[..., None]
    cosine = (0.5 * (x * np.sinc(angle / (2 * pi))) ** 2)[..., None]
    v, w = curvature[..., 0, None], curvature[..., 1, None]
    normal = v * e1 + w * e2
    change = sine * tangent + cosine * normal
    return (
        origin + change,
        np.cos(angle)[..., None] * tangent + sine * normal,
        e1 - v * change,
        e2 - w * change,
    )


def _nodes(n, closed=False):
    nodes = np.arange(n + 1, dtype=np.int64)
    nodes[0] = nodes[-1] = n if closed else -1
    return np.column_stack((nodes[:-1], nodes[1:]))


@dataclass(frozen=True, eq=False)
class RoundTube:
    """Fixed circular geometry with parallel transported transverse frames.

    Path supplies these arrays in panel order. The first two components
    of the frame after the tangent are e1 and e2. Curvature is the pair
    of tangent derivatives along e1 and e2. Joint -1 denotes an open rim.
    Positive joint numbers index axial ring coefficients starting at 1.
    On a closed path the first and last endpoints share the last joint.
    """

    a: float
    m: int
    origin: np.ndarray
    tangent: np.ndarray
    e1: np.ndarray
    e2: np.ndarray
    curvature: np.ndarray
    length: np.ndarray
    section: np.ndarray
    joint: np.ndarray

    @property
    def panels(self) -> int:
        return len(self.length)

    @property
    def closed(self) -> bool:
        """Whether current can circulate through the first ring."""
        return bool(self.joint[0, 0] == self.panels)

    @property
    def rings(self) -> int:
        """Number of independent axial ring profiles."""
        return self.panels - 1 + self.closed

    @property
    def n(self) -> int:
        """Number of independent complex current coefficients."""
        p = 2 * int(self.m) + 1
        return (self.rings + (self.panels if self.m else 0)) * p + self.panels

    def frame(self, i, u):
        """Center, tangent, e1 and e2 at fraction u along panel i."""
        i, u = np.broadcast_arrays(i, u)
        return _axes(
            self.origin[i],
            self.tangent[i],
            self.e1[i],
            self.e2[i],
            self.curvature[i],
            self.length[i] * u,
        )


class Path:
    """Make a tube from straight sections and tangent circular arcs.

    origin is the center of the first ring. direction gives the initial
    tangent. first optionally fixes the azimuthal origin by its projection
    onto the initial cross section. Lengths and radii are in metres.
    """

    def __init__(self, origin, direction, first=None):
        self._p = _point(origin, "origin")
        t = self._t = _unit(direction, "direction")
        e = np.eye(3)[np.argmin(abs(t))] if first is None else _unit(first, "first")
        f = np.cross(t, e)
        if hypot(*f) < 64 * _EPS:
            raise ValueError("first must define a transverse direction")
        self._f = f / hypot(*f)
        self._e = np.cross(self._f, t)
        self._steps = []
        self._size = 0

    def _panels(self, panels):
        n = _count(panels, "panels")
        if self._size + n > _MAX_PANELS:
            raise ValueError("too many panels in the path")
        return n

    def _append(self, length, cuts, curve, drive):
        widths = length * np.diff(cuts)
        if not (widths > 0).all():
            raise ValueError("section has coincident cuts")
        axes = (self._p, self._t, self._e, self._f, curve)
        self._steps.append((axes, widths, length * cuts[:-1], drive))
        self._size += len(widths)

    def line(self, length, panels, *, grading=1, drive=False, move=False):
        """Extend along the current tangent, optionally marking the driven span.

        Positive grading raises fractional cuts to that power. A negative
        exponent grades from the other end. With move=True halve the first
        interval at that end, transferring its other half to its neighbour.
        """
        length = _number(length, "line length")
        n = self._panels(panels)
        power = mesh.coordinates(grading, name="grading")
        if power.ndim or power == 0:
            raise ValueError("grading must be a nonzero scalar")
        if not all(isinstance(x, (bool, np.bool_)) for x in (drive, move)):
            raise ValueError("drive and move must be booleans")
        cuts = np.linspace(0, 1, n + 1)
        cuts = cuts**power if power > 0 else 1 - (1 - cuts) ** (-power)
        if move:
            if n < 2:
                raise ValueError("moving a cut requires at least two panels")
            if power > 0:
                cuts[1] *= 0.5
            else:
                cuts[-2] = 1 - 0.5 * (1 - cuts[-2])
        self._append(length, cuts, np.zeros(2), drive)
        self._p = self._p + length * self._t
        return self

    def arc(self, radius, outgoing, panels):
        """Turn along the shorter circle toward the outgoing tangent."""
        r = _number(radius, "bend radius")
        n = self._panels(panels)
        target = _unit(outgoing, "outgoing")
        transverse = np.array([target @ self._e, target @ self._f])
        sine = hypot(*transverse)
        if sine < 64 * _EPS:
            raise ValueError("outgoing tangent must determine a unique bend plane")
        angle = np.arctan2(sine, self._t @ target)
        if angle / n > pi / 2 + 64 * _EPS:
            raise ValueError("use more panels to limit each turn to a quarter circle")
        curve = transverse / (sine * r)
        self._append(r * angle, np.linspace(0, 1, n + 1), curve, False)
        self._p, _, e, _ = _axes(*self._steps[-1][0], np.asarray(r * angle))
        self._t = target
        self._f = _unit(np.cross(target, e), "frame")
        self._e = np.cross(self._f, target)
        return self

    def tube(self, radius, *, m=2, closed=False) -> RoundTube:
        """Sweep a circular cross section with angular current orders 0 through m.

        For closed=True, end the path at the initial position, tangent and
        transverse frame. This joins the rings without adding a section.
        """
        if not self._steps:
            raise ValueError("empty path")
        if not isinstance(closed, (bool, np.bool_)):
            raise ValueError("closed must be a boolean")
        a = _number(radius, "radius")
        m = _count(m, "m", 0, MAX_ROUND_ORDER)
        axes, widths, positions, _ = zip(*self._steps, strict=True)
        section = np.repeat(np.arange(len(axes)), [len(x) for x in widths])
        args = [np.asarray(x)[section] for x in zip(*axes, strict=True)]
        frames = _axes(*args, np.concatenate(positions))
        joint = _nodes(self._size, closed)
        return snapshot(RoundTube(a, m, *frames, args[-1], np.concatenate(widths), section, joint))

    def port(self, radius, *, m=2, closed=False) -> Port:
        """Apply one volt over the marked straight span of an open or closed tube."""
        flags = np.array([s[-1] for s in self._steps], bool)
        if flags.sum() != 1:
            raise ValueError("mark one line as the driven span")
        tube = self.tube(radius, m=m, closed=closed)
        selected = flags[tube.section]
        gradient = selected.astype(float) / tube.length[selected].sum()
        return Port(tube, mesh._readonly(gradient))


def dipole(start, end, radius, span, *, m=2, arm=24, parts=3, grading=2, first=None) -> Port:
    """Straight open tube with a continuous centered driven span, in metres."""
    a, b = _point(start, "start"), _point(end, "end")
    width = _number(span, "span")
    power = _number(grading, "grading")
    length = hypot(*(b - a))
    if not width < length:
        raise ValueError("drive span must be shorter than the tube")
    side = (length - width) / 2
    path = Path(a, b - a, first)
    path.line(side, arm, grading=power).line(width, parts, drive=True).line(
        side, arm, grading=-power
    )
    return path.port(radius, m=m)


def _storage(tube):
    """Validate shapes and bounds before copying or using native storage."""
    if not isinstance(tube, RoundTube):
        raise TypeError("expected a RoundTube")
    _number(tube.a, "radius")
    _count(tube.m, "m", 0, MAX_ROUND_ORDER)
    if not isinstance(tube.length, np.ndarray) or tube.length.ndim != 1:
        raise ValueError("invalid round tube length")
    n = _count(tube.panels, "panels")
    for name, shape in [
        ("length", (n,)),
        ("curvature", (n, 2)),
        ("section", (n,)),
        ("joint", (n, 2)),
        *[(key, (n, 3)) for key in ("origin", "tangent", "e1", "e2")],
    ]:
        arr = getattr(tube, name)
        dtype = np.int64 if name in ("section", "joint") else np.float64
        if (
            not isinstance(arr, np.ndarray)
            or arr.shape != shape
            or arr.dtype != dtype
            or not arr.flags.c_contiguous
            or not arr.flags.aligned
        ):
            raise ValueError(f"invalid round tube {name}")
    if not np.array_equal(tube.joint, _nodes(n, tube.closed)):
        raise ValueError("invalid rim connectivity")


def _section_ends(tube):
    """Predict each end from the initial frame of its physical section.

    Local seam errors can accumulate beyond the clearance tolerance. Sum
    the lengths in pairs so long sections do not accumulate comparable
    roundoff in the validation itself.
    """
    distance = tube.length.copy()
    step = 1
    while step < tube.panels:
        same = tube.section[step:] == tube.section[:-step]
        if not same.any():
            break
        distance[step:] += np.where(same, distance[:-step], 0.0)
        step *= 2
    first = np.r_[0, np.flatnonzero(np.diff(tube.section)) + 1][tube.section]
    return _axes(
        tube.origin[first],
        tube.tangent[first],
        tube.e1[first],
        tube.e2[first],
        tube.curvature,
        distance,
    )


def validate(tube):
    """Check a single oriented and non-intersecting open or periodic path."""
    _storage(tube)
    a, lengths = _number(tube.a, "radius"), tube.length
    for arr in (tube.origin, tube.tangent, tube.e1, tube.e2, tube.curvature, lengths):
        if not np.isfinite(arr).all():
            raise ValueError("nonfinite tube geometry")
    if np.any(lengths <= 0):
        raise ValueError("invalid axial lengths")
    curvature = np.hypot(*tube.curvature.T)
    if np.any(a * curvature >= 1 - 64 * _EPS):
        raise ValueError("bend radius must exceed tube radius")
    if np.any(curvature * lengths > pi / 2 + 64 * _EPS):
        raise ValueError("a curved panel cannot exceed a quarter turn")
    if tube.section[0] != 0 or not np.isin(np.diff(tube.section), [0, 1]).all():
        raise ValueError("invalid section numbering")
    if np.any(np.diff(tube.curvature, axis=0)[np.diff(tube.section) == 0]):
        raise ValueError("curvature must be constant along each section")
    first = np.r_[0, np.flatnonzero(np.diff(tube.section)) + 1]
    if np.any(np.add.reduceat(curvature * lengths, first) >= pi):
        raise ValueError("a single bend must turn by less than half a circle")
    frame = np.stack((tube.tangent, tube.e1, tube.e2), axis=1)
    if not np.allclose(
        frame @ frame.transpose(0, 2, 1), np.eye(3), rtol=0, atol=64 * _EPS
    ) or not np.all(np.linalg.det(frame) > 0):
        raise ValueError("expected right-handed orthonormal frames")
    ends = _section_ends(tube)
    if not np.isfinite(ends).all() or np.any((ends[0] == tube.origin).all(axis=1)):
        raise ValueError("invalid or unresolved panel endpoint")
    scale = max(np.max(abs(tube.origin)), np.max(lengths), a)
    if min(np.min(lengths), a) <= 512 * _EPS * scale:
        raise ValueError("tube dimensions are unresolved. Use local coordinates and a shift")
    for x, y, unit in zip(
        ends, (tube.origin, tube.tangent, tube.e1, tube.e2), (scale, 1, 1, 1), strict=True
    ):
        if not np.allclose(x[:-1], y[1:], rtol=0, atol=96 * _EPS * unit):
            raise ValueError("path must be continuous and tangent")
        if tube.closed and not np.allclose(x[-1], y[0], rtol=0, atol=96 * _EPS * unit):
            raise ValueError("closed path must return to the initial position, tangent and frame")
    _round_contact.check(tube)


def check_separation(first, second, offset):
    """Require positive air clearance between two validated circular paths.

    Offset translates the second tube relative to the first in metres.
    Each tube's interior is reserved. Nested paths and inconclusive
    near-rim clearances are rejected.
    """
    if not isinstance(first, RoundTube) or not isinstance(second, RoundTube):
        raise TypeError("expected two RoundTubes")
    _round_contact.check(first, second, _point(offset, "relative translation"))


def snapshot(tube) -> RoundTube:
    """Freeze all geometry before assembling the operator."""
    _storage(tube)
    out = RoundTube(
        _number(tube.a, "radius"),
        _count(tube.m, "m", 0, MAX_ROUND_ORDER),
        *(
            mesh._readonly(getattr(tube, key))
            for key in ("origin", "tangent", "e1", "e2", "curvature", "length", "section", "joint")
        ),
    )
    validate(out)
    return out


def triplets(tube, k):
    """Sparse panel-major lifts to vector moments and surface divergence / k.

    For p = 2m+1 the vector rows of each panel are p left values of I,
    p right values, p coefficients of aH and a mean bubble 4u(1-u)B.
    Divergence rows give p constants and one linear term (1-2u).
    Nonconstant harmonics use D=(dI/ds+dH/dphi)/k as independent
    coefficients. Integrating in angle reconstructs the necessary hoop flow.
    """
    _storage(tube)
    k = _number(k, "wavenumber")
    n, m = tube.panels, int(tube.m)
    p = 2 * m + 1
    i = np.arange(n, dtype=np.int32)
    v = i * (3 * p + 1)
    d = i * (p + 1)
    extra = (tube.rings + i) * p
    bubble = tube.n - n + i
    vectors = [(v + 3 * p, bubble, np.ones(n))]
    charges = [(d + p, bubble, 4 / (k * tube.length))]
    if m:
        vectors.append((v + 2 * p, extra, np.ones(n)))
    for j in range(1, p):
        partner = j + 1 if j % 2 else j - 1
        coeff = tube.a * (1 if j % 2 else -1) / ((j + 1) // 2)
        vectors.append((v + 2 * p + partner, extra + j, np.full(n, coeff * k)))
        charges.append((d + j, extra + j, np.ones(n)))
    for side, sign in enumerate((-1, 1)):
        joint = tube.joint[:, side]
        part = joint > 0
        column = (joint[part].astype(np.int32) - 1) * p
        length = tube.length[part]
        charges.append((d[part], column, sign / (k * length)))
        for j in range(p):
            vectors.append((v[part] + side * p + j, column + j, np.ones(tube.rings)))
            if j:
                partner = j + 1 if j % 2 else j - 1
                coeff = tube.a * (1 if j % 2 else -1) / ((j + 1) // 2)
                vectors.append((v[part] + 2 * p + partner, column + j, -sign * coeff / length))

    def pack(parts):
        row, col, val = (np.concatenate(x) for x in zip(*parts, strict=True))
        if not np.isfinite(val).all():
            raise ValueError("nonfinite round current basis")
        return row.astype(np.int32, copy=False), col.astype(np.int32, copy=False), val

    return pack(vectors), pack(charges)


def maps(tube, k):
    """Dense equivalent of triplets for small checks."""
    _storage(tube)
    p = 2 * int(tube.m) + 1
    rows = tube.panels * (3 * p + 1), tube.panels * (p + 1)
    if sum(rows) * tube.n * 8 > 1 << 30:
        raise MemoryError("use round.triplets for large current spaces")
    result = []
    for n, (a, b, y) in zip(rows, triplets(tube, k), strict=True):
        matrix = np.zeros((n, tube.n))
        matrix[a, b] = y
        result.append(matrix)
    return tuple(result)


def restriction(tube, orders):
    """Select current coefficients for one highest angular order per path section.

    orders holds one integer from 0 to tube.m for each section of the path,
    in path order. Return the increasing indices of the kept coefficients
    as a 1D int64 tensor on the CPU, or None when every section keeps the
    full order.

    Cosine and sine of an order are kept or dropped together. A ring
    between panels keeps the lower of their two orders, so the dropped
    axial harmonics fall linearly to zero across the adjoining panel, as
    at an open rim. Order 0 also drops the uniform hoop current, as on a
    tube built with m=0. Net axial current and bubbles are always kept.
    """
    _storage(tube)
    m = int(tube.m)
    sections = int(tube.section[-1]) + 1
    if not isinstance(orders, (tuple, list)) or len(orders) != sections:
        raise ValueError(f"expected one angular order for each of the {sections} path sections")
    chosen = np.array([_count(x, "angular order", 0, m) for x in orders], dtype=np.int64)
    if (chosen == m).all():
        return None
    panel = chosen[tube.section]
    ring = np.full(tube.rings, m, dtype=np.int64)
    for side in range(2):
        joint = tube.joint[:, side]
        part = joint > 0
        ring[joint[part] - 1] = np.minimum(ring[joint[part] - 1], panel[part])
    harmonic = (np.arange(2 * m + 1) + 1) // 2
    extra = harmonic <= panel[:, None]
    extra[:, 0] = panel > 0
    keep = np.concatenate(
        ((harmonic <= ring[:, None]).ravel(), extra.ravel(), np.ones(tube.panels, bool))
    )
    return torch.from_numpy(np.flatnonzero(keep).astype(np.int64, copy=False))


def drive(port: Port):
    """Test the unit axial potential rise with the same weights used to read current.

    drive holds the voltage gradient per metre of centerline. The local
    impressed field divides this by the longitudinal metric on a bend.
    The same functional gives mean current over a uniform 1 V source.
    """
    t = port.surface
    _storage(t)
    gradient = mesh.coordinates(port.drive, name="drive")
    if gradient.shape != (t.panels,):
        raise ValueError("expected an axial voltage gradient on each panel")
    y = t.length * gradient
    out = np.zeros(t.n)
    p = 2 * int(t.m) + 1
    out[: t.rings * p : p] = (np.roll(y, -1)[: t.rings] + y[: t.rings]) * 0.5
    out[-t.panels :] = y * (2 / 3)
    if not np.isfinite(out).all():
        raise ValueError("nonfinite tested voltage")
    return out


def current(body: Currents, panel, u):
    """Axial ring integral in amperes at fixed panel fractions, positive along the path."""
    t = body.surface
    if not isinstance(t, RoundTube):
        raise TypeError("expected currents on a RoundTube")
    mesh._check_fixed(panel, "panel")
    mesh._check_fixed(u, "panel fraction")
    i, fraction = np.broadcast_arrays(np.asarray(panel), np.asarray(u))
    x = mesh.coordinates(fraction, name="panel fraction")
    if (
        i.dtype.kind not in "iu"
        or (i < 0).any()
        or (i >= t.panels).any()
        or (x < 0).any()
        or (x > 1).any()
    ):
        raise ValueError("expected valid panels and fractions between 0 and 1")
    j = body.j
    if not isinstance(j, torch.Tensor) or j.shape != (t.n,):
        raise ValueError("expected one current coefficient for each unknown")
    p = 2 * int(t.m) + 1
    values = j[: t.rings * p : p]
    if t.closed:
        endpoints = torch.cat((values[-1:], values))
    else:
        endpoints = torch.cat((j.new_zeros(1), values, j.new_zeros(1)))
    ix = torch.tensor(i.copy(), dtype=torch.int64, device=j.device)
    f = torch.tensor(x.copy(), dtype=torch.float64, device=j.device)
    return (
        (1 - f) * endpoints[ix] + f * endpoints[ix + 1] + 4 * f * (1 - f) * j[t.n - t.panels + ix]
    )
