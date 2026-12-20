"""Oriented triangular surfaces with signed, shared edge currents.

Use a separate surface for each connected piece of metal and one closed
surface for the solid. Connectivity is fixed. Translations belong to the
solve, so constructing the mesh never detaches a live geometry parameter.
"""

from numbers import Integral

import numpy as np
import torch

from .types import Surface


_EPS = np.finfo(np.float64).eps


def check_size(faces):
    """Guard mesh construction independently of the tighter dense solve limit."""
    if isinstance(faces, bool) or not isinstance(faces, Integral) or not 1 <= faces <= 1_000_000:
        raise ValueError("a surface needs between 1 and 1,000,000 triangles")


def _check_fixed(value, name):
    if isinstance(value, torch.Tensor):
        if value.requires_grad or torch.autograd.forward_ad.unpack_dual(value).tangent is not None:
            raise ValueError(f"{name} must be fixed. Pass a live translation to the solve instead.")
    elif isinstance(value, (tuple, list)):
        for x in value:
            _check_fixed(x, name)


def coordinates(points, *, name="points"):
    """Return finite real float64 coordinates, retaining scalar and vector shape."""
    _check_fixed(points, name)
    p = np.asarray(points)
    if p.dtype.kind not in "fiu":
        raise ValueError(f"{name} must be finite real coordinates")
    with np.errstate(over="ignore"):
        p = np.asarray(p, dtype=np.float64, order="C")
    if not np.isfinite(p).all():
        raise ValueError(f"{name} must be finite real coordinates")
    return p


def _check_fans(triangles, count):
    """Require one ring or one open fan of triangles at every vertex.

    Each triangle (a,b,c) links the neighbours b to c in the fan around
    a. Edge orientation already guarantees at most one predecessor and
    successor, but two fans meeting at a single point remain possible.
    """
    links = [{} for _ in range(count)]
    for a, b, c in triangles.tolist():
        links[a][b] = c
        links[b][c] = a
        links[c][a] = b
    for fan in links:
        if not fan:
            raise ValueError("surface contains unused vertices")
        ends = fan.keys() - fan.values()
        current = next(iter(ends or fan))
        left = set(fan)
        while current in left:
            left.remove(current)
            current = fan[current]
        if left:
            raise ValueError("nonmanifold vertex with multiple fans of triangles")

    seen = {0}
    todo = [0]
    while todo:
        neighbours = links[todo.pop()].keys() - seen
        seen.update(neighbours)
        todo.extend(neighbours)
    if len(seen) != count:
        raise ValueError("use one connected surface per body")


def _mapping(points, triangles, closed):
    if not isinstance(closed, (bool, np.bool_)):
        raise ValueError("closed must be a boolean")
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("expected finite Cartesian points of shape (V, 3)")
    if triangles.ndim != 2 or triangles.shape[1] != 3 or not len(triangles):
        raise ValueError("expected nonempty triangle indices of shape (F, 3)")
    check_size(len(triangles))
    if len(points) > len(triangles) + 2:
        raise ValueError("too many vertices for one connected surface")
    if triangles.min() < 0 or triangles.max() >= len(points):
        raise ValueError("triangle vertex index out of range")
    if len(np.unique(points, axis=0)) != len(points):
        raise ValueError("duplicate points. Reuse indices for shared vertices")
    if len(np.unique(np.sort(triangles, axis=1), axis=0)) != len(triangles):
        raise ValueError("duplicate triangles")

    a, b, c = np.moveaxis(points[triangles], 1, 0)
    with np.errstate(over="ignore", invalid="ignore"):
        normal = np.cross(b - a, c - a)
        area = np.linalg.norm(normal, axis=1)
        scale = np.maximum(np.linalg.norm(b - a, axis=1), np.linalg.norm(c - a, axis=1))
        if not np.isfinite(area).all() or (area <= (64 * _EPS) * scale**2).any():
            raise ValueError("degenerate triangle or unresolved area")
        if closed:
            # Six times the signed volume. Translate to reduce cancellation.
            volume = ((a - a[0]) * normal).sum()
            if not np.isfinite(volume) or volume <= 0:
                raise ValueError("a dielectric requires outward orientation and positive volume")

    # Each edge has one opposite vertex on a rim, two in the interior.
    start = np.roll(triangles, -1, axis=1).ravel()
    end = np.roll(triangles, -2, axis=1).ravel()
    key = np.stack((np.minimum(start, end), np.maximum(start, end)), axis=-1)
    _, ids, count = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    ids = ids.ravel()
    if count.max() > 2:
        raise ValueError("nonmanifold edge shared by more than two triangles")
    interior = count == 2
    if closed and not interior.all():
        raise ValueError("a dielectric requires a closed surface without free edges")
    if not closed and interior.all():
        raise ValueError("closed metal is unsupported. Use an open conducting surface")
    if not interior.any():
        raise ValueError("an open conductor needs at least one shared edge to carry current")
    sign = np.sign(start - end)
    if np.any(np.bincount(ids, weights=sign)[interior]):
        raise ValueError("inconsistent triangle orientations along a shared edge")
    _check_fans(triangles, len(points))
    labels = (interior.cumsum() * interior)[ids] * sign
    return np.ascontiguousarray(labels.reshape(-1, 3), dtype=np.int32)


def _readonly(a):
    """Own the buffers and protect topology and coordinates against mutation."""
    return np.frombuffer(a.tobytes(), dtype=a.dtype).reshape(a.shape)


def surface(points, triangles, *, closed=False) -> Surface:
    """Build one connected surface in metres with zero-based triangle indices.

    For an open conductor, each shared edge carries a signed current and
    each free edge carries zero. For a dielectric, set closed=True and
    orient faces counterclockwise when seen from outside.
    """
    p = coordinates(points)
    t = np.asarray(triangles)
    if t.dtype.kind not in "iu":
        raise ValueError("triangle indices must be integers")
    t = np.ascontiguousarray(t, dtype=np.int64)
    labels = _mapping(p, t, closed)
    return Surface(_readonly(p), _readonly(t), _readonly(labels))


def validate(surface, *, closed=False):
    """Reject invalid arrays and forged edge labels before native assembly."""
    if not isinstance(surface, Surface):
        raise TypeError("expected a Surface")
    for a, dtype in (
        (surface.points, np.float64),
        (surface.triangles, np.int64),
        (surface.mapping, np.int32),
    ):
        if (
            not isinstance(a, np.ndarray)
            or a.dtype != dtype
            or not a.flags.c_contiguous
            or not a.flags.aligned
        ):
            raise ValueError("invalid surface storage. Use mesh.surface to build the mesh")
    labels = _mapping(surface.points, surface.triangles, closed)
    if not np.array_equal(surface.mapping, labels):
        raise ValueError("surface mapping does not match its oriented edges")


def _pairs(a, b, tol):
    """Candidate triangle pairs, with a bounded working set even for dense overlap."""
    lo = a.min(axis=1) - tol
    hi = a.max(axis=1) + tol
    low = b.min(axis=1)
    high = b.max(axis=1)
    if (hi.max(axis=0) < low.min(axis=0)).any() or (high.max(axis=0) < lo.min(axis=0)).any():
        return
    rows = max(1, 65536 // len(b))
    for i in range(0, len(a), rows):
        part = slice(i, i + rows)
        overlap = (lo[part, 0, None] <= high[:, 0]) & (hi[part, 0, None] >= low[:, 0])
        for axis in (1, 2):
            overlap &= lo[part, axis, None] <= high[:, axis]
            overlap &= hi[part, axis, None] >= low[:, axis]
        left, right = overlap.nonzero()
        if a is b:
            keep = left + i < right
            left, right = left[keep], right[keep]
        for j in range(0, len(left), 4096):
            yield left[j : j + 4096] + i, right[j : j + 4096]


def _crossings(a, b, tol):
    """Separating axis test for pairs of closed triangles, including coplanar pairs."""
    origin = a[:, :1]
    a, b = a - origin, b - origin
    u, v = np.roll(a, -1, axis=1) - a, np.roll(b, -1, axis=1) - b
    na, nb = np.cross(u[:, 0], u[:, 1]), np.cross(v[:, 0], v[:, 1])
    # The two face normals and nine edge products suffice off the
    # common plane. In-plane outward normals also test two flat panels.
    axes = np.concatenate(
        (
            na[:, None],
            nb[:, None],
            np.cross(u[:, :, None], v[:, None, :]).reshape(len(a), 9, 3),
            np.cross(na[:, None], u),
            np.cross(nb[:, None], v),
        ),
        axis=1,
    )
    left = np.einsum("nij,nkj->nik", a, axes)
    right = np.einsum("nij,nkj->nik", b, axes)
    pad = tol * np.linalg.norm(axes, axis=2)
    return (
        (left.max(axis=1) + pad >= right.min(axis=1))
        & (right.max(axis=1) + pad >= left.min(axis=1))
    ).all(axis=1)


def _inside(point, triangles):
    """Total solid angle at a point known to be clear of the boundary."""
    rays = triangles - point
    rays /= np.linalg.norm(rays, axis=-1, keepdims=True)
    a, b, c = np.moveaxis(rays, 1, 0)
    triple = (a * np.cross(b, c)).sum(axis=1)
    half_angles = np.arctan2(triple, 1 + (a * b + b * c + c * a).sum(axis=1))
    # Winding number is either one or zero for a connected, consistently
    # oriented enclosure. Near-boundary ambiguity should not certify air.
    winding = np.abs(half_angles.sum()) / (2 * np.pi)
    return not (winding < 0.5)


def check_separation(first, second, offset, *, closed=False):
    """Require disjoint validated meshes and, for a solid, exterior metal.

    Offset translates the second surface relative to the first in metres.
    Set closed=True when the second surface is the dielectric. The first
    surface can also be a closed integration shell surrounding the solid.
    """
    offset = coordinates(offset, name="relative translation")
    if offset.shape != (3,):
        raise ValueError("relative translation must have shape (3,)")
    a = first.xyz
    with np.errstate(over="ignore"):
        b = second.xyz + offset
    if not np.isfinite(b).all():
        raise ValueError("invalid translated coordinates")
    scale = max(abs(a).max(), abs(b).max(), abs(offset).max())
    tol = (32 * _EPS) * scale
    for i, j in _pairs(a, b, tol):
        hit = _crossings(a[i], b[j], tol)
        if hit.any():
            k = hit.argmax()
            raise ValueError(f"surfaces touch or intersect at triangles {i[k]} and {j[k]}")
    # A connected mesh cannot go from exterior to interior without
    # crossing the boundary, so any vertex suffices after the checks above.
    point = a[0, 0]
    if (
        closed
        and (point >= b.min(axis=(0, 1))).all()
        and (point <= b.max(axis=(0, 1))).all()
        and _inside(point, b)
    ):
        raise ValueError("surface lies inside the dielectric. Positive air clearance is required")
