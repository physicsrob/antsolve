"""Open conducting sleeves, exposed shoulders and metal junctions.

Each assembly is one consistently oriented triangular sheet. A single
edge flux connects adjoining panels, including at changes of diameter
and around a weld. Dimensions are fixed in metres.
"""

from dataclasses import dataclass
from math import pi
from numbers import Integral

import numpy as np
import torch

from .._conventions import _positive
from . import budget, mesh
from .round import _number, _point, _unit
from .tube import _polygon, _triangles
from .types import Currents, Port, Surface


@dataclass(frozen=True, eq=False)
class TubeAssembly:
    """One conductor and all its drives, in arm and then profile order.

    Each entry of arms selects that arm's triangles from surface. Every
    profile panel adds two triangles per side. A central block, if present,
    precedes the arms. Pass ports to DefaultSolver.prepare_surfaces or supply
    surface as a passive metal.
    """

    surface: Surface
    ports: tuple[Port, ...]
    arms: tuple[slice, ...]
    around: int

    def current(self, body: Currents, arm=0) -> torch.Tensor:
        """Net amperes along an arm across every polygon, including both ends.

        Positive follows the profile. With branches this points away from
        the junction. The first cut of a welded arm follows its seam.
        """
        if isinstance(arm, bool) or not isinstance(arm, Integral) or not 0 <= arm < len(self.arms):
            raise ValueError("invalid arm number")
        s = self.surface
        if (
            not isinstance(body, Currents)
            or not isinstance(body.surface, Surface)
            or not np.array_equal(s.points, body.surface.points)
            or not np.array_equal(s.triangles, body.surface.triangles)
            or not np.array_equal(s.mapping, body.surface.mapping)
            or not isinstance(body.j, torch.Tensor)
            or body.j.shape != (s.n,)
        ):
            raise ValueError("expected currents on this tube assembly")
        # The first triangle of each quad sees the lower edge as outgoing
        # toward the origin, opposite the requested sign. All tips are free.
        labels = -s.mapping[self.arms[arm]][::2, 2].reshape(-1, self.around)
        indices = torch.tensor(labels, dtype=torch.int64, device=body.j.device)
        j = torch.cat((body.j.new_zeros(1), body.j))
        flux = (indices.sign() * j[indices.abs()]).sum(dim=1)
        return torch.cat((flux, j[:1]))


class TubeProfile:
    """Axial and radial sections of a thin open tube, starting at radius."""

    def __init__(self, radius):
        self._start = _number(radius, "radius")
        self._sections = []
        self._panels = 0

    def _append(self, length, radius, panels, drive, graded):
        n = _positive(panels, "panels")
        mesh.check_size(6 * (self._panels + n))
        if not all(isinstance(x, (bool, np.bool_)) for x in (drive, graded)):
            raise ValueError("drive and graded must be booleans")
        self._sections.append((length, radius, n, drive, graded))
        self._panels += n
        return self

    @property
    def _end(self):
        return self._sections[-1][1] if self._sections else self._start

    def line(self, length, panels, *, radius=None, drive=False, graded=False):
        """Extend along the axis, optionally tapering linearly to radius.

        A driven section gets a uniform axial voltage gradient integrating
        to one peak volt. Each drive becomes a separate port. With graded=True
        the cuts cluster toward both ends with cosine spacing.
        """
        length = _number(length, "length")
        end = self._end if radius is None else _number(radius, "radius")
        return self._append(length, end, panels, drive, graded)

    def step(self, radius, panels=1):
        """Join a different radius in the same plane by an exposed annulus.

        Radial cuts form a geometric progression. The shared edge currents
        can differ between successive cuts, allowing charge on the annulus.
        """
        end = _number(radius, "radius")
        if end == self._end:
            raise ValueError("a step requires a change of radius")
        return self._append(0.0, end, panels, False, False)

    def build(self, start, direction, *, around=8) -> TubeAssembly:
        """Build a single profile along direction, with its first rim at start."""
        axis = _unit(direction, "direction")
        center = _point(start, "start")
        metal = _Builder(around, [self])
        radial = _polygon(axis, 1.0, metal.n)
        first = center + self._start * radial
        metal.arm(self, center, axis, radial, metal.vertices(first))
        return metal.finish()


class _Builder:
    def __init__(self, around, profiles, extra=0):
        n = _positive(around, "around")
        if n < 3:
            raise ValueError("around must be at least three")
        if not all(isinstance(p, TubeProfile) and p._panels for p in profiles):
            raise ValueError("expected a nonempty TubeProfile per arm")
        faces = extra + 2 * n * sum(p._panels for p in profiles)
        mesh.check_size(faces)
        # Allocate full three-vector fields only after checking the product.
        ports = sum(int(section[3]) for p in profiles for section in p._sections)
        if 24 * faces * ports > budget.DEFAULT_LIMIT_BYTES:
            raise ValueError("port fields exceed the default surface memory budget")
        self.n = n
        self.points = []
        self.faces = []
        self.arms = []
        self.drives = []
        self.vertex_count = 0
        self.face_count = 0

    def vertices(self, xyz):
        flat = xyz.reshape(-1, 3)
        self.points.append(flat)
        start = self.vertex_count
        self.vertex_count += len(flat)
        return np.arange(start, self.vertex_count).reshape(xyz.shape[:-1])

    def triangles(self, faces):
        self.faces.append(faces)
        self.face_count += len(faces)

    def strip(self, indices):
        faces = _triangles(len(indices) - 1, self.n)
        self.triangles(indices.ravel()[faces])

    def arm(self, profile, origin, axis, radial, rim, trim=None):
        """Follow a meridian from the initial rim outward. Welds trim its first band."""
        start = self.face_count
        r = profile._start
        distance = 0.0
        for length, end, count, drive, graded in profile._sections:
            u = np.linspace(0, 1, count + 1)[1:, None, None]
            if graded:
                u = np.sin((pi / 2) * u) ** 2
            if length:
                z = distance + length * u
                radii = r if r == end else (1 - u) * r + u * end
            else:
                z = distance
                radii = np.geomspace(r, end, count + 1)[1:, None, None]
            if trim is not None:
                if drive or r != end or length <= trim.max():
                    raise ValueError("start each weld with a passive cylinder beyond the seam")
                z = z + (1 - u) * trim[:, None]
                trim = None
            vertices = self.vertices(origin + z * axis + radii * radial)
            first = self.face_count
            self.strip(np.vstack((rim, vertices)))
            if drive:
                self.drives.append((slice(first, self.face_count), axis / length))
            rim = vertices[-1]
            r = end
            distance += length
        self.arms.append(slice(start, self.face_count))

    def finish(self):
        s = mesh.surface(np.concatenate(self.points), np.concatenate(self.faces))
        ports = []
        for region, field in self.drives:
            drive = np.zeros((self.face_count, 3))
            drive[region] = field
            ports.append(Port(s, mesh._readonly(drive)))
        return TubeAssembly(s, tuple(ports), tuple(self.arms), self.n)


_TOL = 256 * np.finfo(float).eps


def _branches(arms, around):
    n = _positive(around, "around")
    if n % 4:
        raise ValueError("use a multiple of four sides around a junction")
    if (
        not isinstance(arms, (tuple, list))
        or len(arms) < 3
        or not all(isinstance(a, (tuple, list)) and len(a) == 2 for a in arms)
    ):
        raise ValueError("give at least three (direction, profile) arms")
    directions, profiles = zip(*arms, strict=True)
    axes = np.array([_unit(t, "direction") for t in directions])
    return axes, profiles, n


def welded_tubes(center, arms, *, around=8) -> TubeAssembly:
    """Join coplanar equal-radius tubes along the bisectors between arms.

    Supply at least three (direction, TubeProfile) pairs. Each profile
    measures length from center. Begin with a passive cylinder extending
    beyond the weld. Arms can change diameter farther out. Use a multiple
    of four sides and leave no angular gap larger than half a turn.
    """
    origin = _point(center, "center")
    axes, profiles, n = _branches(arms, around)
    metal = _Builder(n, profiles)
    a = profiles[0]._start
    if any(p._start != a for p in profiles):
        raise ValueError("welded arms must have the same initial radius")

    normals = np.cross(axes[0], axes)
    normal = _unit(normals[np.linalg.norm(normals, axis=1).argmax()], "weld plane")
    if np.max(np.abs(axes @ normal)) > _TOL:
        raise ValueError("welded arms must be coplanar")
    transverse = np.cross(normal, axes)
    angle = np.arctan2(axes @ transverse[0], axes @ axes[0])
    order = np.argsort(angle)
    gaps = np.diff(np.r_[angle[order], angle[order[0]] + 2 * pi])
    if gaps.min() <= _TOL or gaps.max() > pi + _TOL:
        raise ValueError("use distinct directions with no angular gap over 180 degrees")

    # Two common poles. Between each adjacent pair a half-rim of one
    # tube is exactly the reversed half-rim of its neighbour. Share IDs
    # by construction, without merging nearby coordinates by tolerance.
    q = n // 4
    rims = np.empty((len(arms), n), dtype=np.int64)
    rims[:, [q, -q]] = metal.vertices(origin + a * np.stack((normal, -normal)))
    phi = np.arange(n)[:, None] * (2 * pi / n)
    c = np.cos(phi)
    c[[q, -q]] = 0
    radial = c * transverse[:, None] + np.sin(phi) * normal
    trim = np.zeros((len(arms), n))
    half = np.arange(1 - q, q)
    opposite = 2 * q - half
    for i, j, gap in zip(order, np.roll(order, -1), gaps, strict=True):
        # Equal axial projections give z = a cos(phi) cot(gap / 2).
        z = a * c[half, 0] / np.tan(gap / 2)
        trim[i, half] = trim[j, opposite] = z
        points = origin + a * radial[i, half] + z[:, None] * axes[i]
        rims[i, half] = rims[j, opposite] = metal.vertices(points)

    for i, profile in enumerate(profiles):
        metal.arm(profile, origin, axes[i], radial[i], rims[i], trim[i])
    return metal.finish()


def _block_frame(axes):
    """Orient a block to the first two nonparallel arm directions."""
    first = axes[0]
    third = _unit(np.cross(first, axes[np.argmin(abs(axes @ first))]), "block axes")
    frame = np.stack((first, np.cross(third, first), third))
    local = axes @ frame.T
    directions = local.round().astype(int)
    if np.max(abs(local - directions)) > _TOL or len(np.unique(directions, axis=0)) != len(axes):
        raise ValueError("use distinct orthogonal or opposing directions at a block")
    return frame, directions


def tube_hub(center, side, arms, *, around=8, rings=2) -> TubeAssembly:
    """Attach three to six tubes to a conducting cube of given side length.

    Each (direction, TubeProfile) pair starts at a face center, so arm
    lengths exclude the block. Directions must be orthogonal or opposite.
    The block is hollow and open into the tubes. Use a multiple of four
    sides per tube. Each pierced face has rings bands from rim to square,
    concentrated toward the tube. Other faces use around / 4 square cells
    per side.
    """
    center = _point(center, "center")
    half = _number(side, "side") / 2
    rings = _positive(rings, "rings")
    axes, profiles, n = _branches(arms, around)
    q = n // 4
    if len(arms) > 6:
        raise ValueError("a block has only six faces")
    extra = 4 * (6 - len(arms)) * q**2 + 2 * len(arms) * n * rings
    metal = _Builder(n, profiles, extra)
    if any(p._start >= half for p in profiles):
        raise ValueError("the initial radius must be less than half the block side")
    frame, directions = _block_frame(axes)

    # Work on an integer lattice until all twelve outer edges have
    # common vertex IDs. On a pierced face keep only the square border.
    coordinate = np.arange(-q, q + 1, 2)
    x = coordinate[:-1]
    y = np.full_like(x, q)
    u = np.r_[y, -x, -y, x]
    v = np.r_[x, y, -x, -y]
    local = []
    squares = []
    sides = np.eye(3, dtype=int)
    faces = [None] * len(arms)
    offset = 0
    for t in np.vstack((sides, -sides)):
        e = sides[(abs(t).argmax() + 1) % 3]
        f = np.cross(t, e)
        arm = np.flatnonzero((directions == t).all(axis=1))
        if arm.size:
            points = q * t + u[:, None] * e + v[:, None] * f
            faces[arm[0]] = (slice(offset, offset + n), t, e, f)
        else:
            # Four triangles per square preserve the symmetry of a
            # four-radial hub even with an odd number of cells per side.
            grid = coordinate[:, None, None] * e + coordinate[None, :, None] * f
            centers = grid[:-1, :-1] + e + f
            points = q * t + np.vstack((grid.reshape(-1, 3), centers.reshape(-1, 3)))
            ids = offset + np.arange((q + 1) ** 2).reshape(q + 1, q + 1)
            quads = ids[:-1, :-1].reshape(-1, 1) + [0, q + 1, q + 2, 1]
            mid = offset + ids.size + np.arange(q**2)
            tris = np.stack(
                (quads, np.roll(quads, -1, axis=1), np.broadcast_to(mid[:, None], quads.shape)),
                axis=2,
            )
            squares.append(tris.reshape(-1, 3))
        local.append(points)
        offset += len(points)
    grid, index = np.unique(np.concatenate(local), axis=0, return_inverse=True)
    ids = metal.vertices(center + (half / q) * (grid @ frame))[index.ravel()]
    if squares:
        metal.triangles(ids[np.concatenate(squares)])

    phi = np.arange(n)[:, None] * (2 * pi / n) - pi / 4
    starts = []
    for (border, t, e, f), p in zip(faces, profiles, strict=True):
        t, e, f = np.stack((t, e, f)) @ frame
        radial = np.cos(phi) * e + np.sin(phi) * f
        origin = center + half * t
        outer = (half / q) * (u[:, None] * e + v[:, None] * f)
        r = p._start
        fraction = (np.geomspace(r, half, rings + 1)[:-1] - r) / (half - r)
        weight = fraction[:, None, None]
        vertices = metal.vertices(origin + (1 - weight) * r * radial + weight * outer)
        metal.strip(np.vstack((ids[border], vertices[::-1])))
        starts.append((p, origin, t, radial, vertices[0]))
    for start in starts:
        metal.arm(*start)
    return metal.finish()
