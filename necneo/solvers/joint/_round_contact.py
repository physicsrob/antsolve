"""Conservative air-clearance tests for sweeps of circular sections."""

from dataclasses import dataclass
from itertools import combinations
from math import cos, hypot, sin

import numpy as np

from . import mesh


@dataclass
class _Piece:
    centers: np.ndarray  # the two end disks
    tangents: np.ndarray
    a: float
    k: float  # curvature magnitude
    normal: np.ndarray  # initial principal normal, zero on lines
    turn: float

    @property
    def error(self):
        # At each fixed point in the transported disk the swept arc has
        # radius at most 1/k + a. Its chord belongs to the convex hull of
        # the end disks. Inflate that hull by the largest sagitta.
        return 2 * (1 / self.k + self.a) * sin(self.turn / 4) ** 2 if self.k else 0.0

    def halves(self):
        h = self.turn / 2
        t, n = self.tangents[0], self.normal
        mid = self.centers[0] + (sin(h) * t + 2 * sin(h / 2) ** 2 * n) / self.k
        tangent, normal = cos(h) * t + sin(h) * n, cos(h) * n - sin(h) * t
        left = _Piece(
            np.stack((self.centers[0], mid)), np.stack((t, tangent)), self.a, self.k, n, h
        )
        right = _Piece(
            np.stack((mid, self.centers[1])),
            np.stack((tangent, self.tangents[1])),
            self.a,
            self.k,
            normal,
            h,
        )
        return left, right

    def bounds(self, axes):
        center = self.centers @ axes.T
        # The cross product stays accurate for an end-on view of a disk.
        width = self.a * np.linalg.norm(np.cross(self.tangents[:, None], axes), axis=2)
        if self.k:
            # The chordal error lies entirely in the bend plane.
            margin = self.error * np.hypot(axes @ self.tangents[0], axes @ self.normal)
            width += margin
        return (center - width).min(axis=0), (center + width).max(axis=0)

    def support(self, axis):
        """A point farthest along axis in the convex hull of the two end disks."""
        radial = axis - self.tangents * (self.tangents @ axis)[:, None]
        length = np.linalg.norm(radial, axis=1)
        i = np.argmax(self.centers @ axis + self.a * length)
        if length[i] == 0:
            return self.centers[i]
        return self.centers[i] + self.a * (radial[i] / length[i])

    def offsets(self, points):
        """Connect the closest point of the chord to each opposing endpoint."""
        a, b = self.centers
        u = b - a
        f = ((points - a) @ u / (u @ u)).clip(0, 1)
        return (points - a) - f[:, None] * u


def _separating_plane(x, y, tol):
    # The shortest connector of two finite chords either ends at a tip
    # or runs normal to both. Include end normals to resolve axial gaps
    # much smaller than a tube diameter. Any separating plane suffices.
    cross = np.cross(x.centers[1] - x.centers[0], y.centers[1] - y.centers[0])
    axes = np.vstack((cross, x.offsets(y.centers), y.offsets(x.centers), x.tangents, y.tangents))
    length = np.linalg.norm(axes, axis=1)
    valid = length > 0
    axes = axes[valid] / length[valid, None]
    x0, x1 = x.bounds(axes)
    y0, y1 = y.bounds(axes)
    return (np.maximum(x0 - y1, y0 - x1) > tol).any()


def _nearest(points):
    """Closest point to the origin on a simplex of at most four vertices."""
    nearest = min(points, key=lambda x: hypot(*x))
    best, result = hypot(*nearest), (nearest, (nearest,))
    for count in range(len(points), 1, -1):
        for face in combinations(points, count):
            p = face[0]
            # The nearest point lies on a face whose unconstrained
            # projection has nonnegative barycentric coordinates.
            edges = (np.asarray(face[1:]) - p).T
            weights = np.linalg.lstsq(edges, -p, rcond=None)[0]
            if weights.min() < 0 or weights.sum() > 1:
                continue
            p = p + edges @ weights
            if count == len(points):
                return p, face
            if hypot(*p) < best:
                best, result = hypot(*p), (p, face)
    return result


def _rim_clear(x, y, tol):
    # The closest points of oblique rims may require a different axis.
    # Use the Gilbert-Johnson-Keerthi search on the difference of the
    # two end-disk hulls. Only the full, padded bounds can certify air.
    direction = y.centers.mean(axis=0) - x.centers.mean(axis=0)
    simplex = ()
    for _ in range(32):
        distance = hypot(*direction)
        if distance <= tol:
            return False
        axis = direction / distance
        closest = y.support(-axis) - x.support(axis)
        if closest @ axis > tol:
            _, upper = x.bounds(axis[None])
            lower, _ = y.bounds(axis[None])
            return lower[0] - upper[0] > tol
        direction, simplex = _nearest((*simplex, closest))
        if len(simplex) == 4:
            return False
    return False


def _clear(first, second, tol):
    # Bound refinement for almost parallel sweeps with marginal clearance.
    waiting = [(first, second)]
    for _ in range(8192):
        if not waiting:
            return True
        x, y = waiting.pop()
        if _separating_plane(x, y, tol):
            continue
        if x.error < y.error:
            x, y = y, x
        if x.error <= tol:
            # Search the original end disks once. Artificial rims at
            # every refinement cut need no separate contact search.
            return _rim_clear(first, second, tol)
        waiting.extend((half, y) for half in x.halves())
    return False


def _pieces(tube, offset):
    # Work per physical section so clearance does not depend on axial
    # mesh density. The path checker has already verified each section.
    begin = np.r_[0, np.flatnonzero(np.diff(tube.section)) + 1]
    last = np.r_[begin[1:], tube.panels] - 1
    end, tangent, _, _ = tube.frame(last, 1.0)
    centers = np.stack((tube.origin[begin], end), axis=1) + offset
    if np.any((centers[:, 0] == centers[:, 1]).all(axis=1)):
        raise ValueError("unresolved translated tube section")
    tangents = np.stack((tube.tangent[begin], tangent), axis=1)
    v, w = tube.curvature[begin].T
    k = np.hypot(v, w)
    n = (v[:, None] * tube.e1[begin] + w[:, None] * tube.e2[begin]) / np.where(k, k, 1)[:, None]
    angle = k * np.add.reduceat(tube.length, begin)
    pieces = [
        _Piece(c, t, tube.a, curvature, normal, turn)
        for c, t, curvature, normal, turn in zip(centers, tangents, k, n, angle, strict=True)
    ]
    # Use the same enclosures for the broad phase on coordinate axes.
    pad = np.array([p.error for p in pieces])[:, None, None]
    width = tube.a * np.linalg.norm(np.cross(tangents[:, :, None], np.eye(3)), axis=3)
    low, high = centers - width - pad, centers + width + pad
    return pieces, np.stack((low.min(axis=1), high.max(axis=1)), axis=1)


def check(first, second=None, offset=0.0):
    """Require positive clearance. With one path, check for self contact."""
    if second is None and first.section[-1] < 2:
        return
    with np.errstate(over="ignore"):
        x, a = _pieces(first, 0.0)
        y, b = (x, a) if second is None else _pieces(second, offset)
    scale = np.max((np.abs(a).max(), np.abs(b).max(), np.abs(offset).max()))
    if not np.isfinite(scale):
        raise ValueError("invalid translated tube coordinates")
    tol = 512 * np.finfo(float).eps * scale
    for left, right in mesh._pairs(a, b, tol):
        if second is None:
            # Tangency and a turn shorter than pi keep each adjoining
            # section strictly on its own side of the common end plane
            # except at the shared ring. For an arc the nearest point of
            # each disk is (1/k - a) sin(turn) away from that plane.
            distance = abs(left - right)
            keep = distance > 1
            if first.closed:
                keep &= distance != len(x) - 1
            left, right = left[keep], right[keep]
        for i, j in zip(left, right, strict=True):
            if not _clear(x[i], y[j], tol):
                raise ValueError(f"tube sections {i} and {j} touch or lack resolved air clearance")
