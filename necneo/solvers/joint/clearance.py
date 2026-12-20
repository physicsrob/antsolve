"""Separate swept conductors from triangulated sheets, solids and flux boxes.

Reserve the interior of a round conductor through its flat end planes.
This rejects inserting another object into an open tube, but permits
a positive axial end gap smaller than the tube radius.
"""

from math import sin

import numpy as np

from . import mesh, solid


def _clip(vertices, z, side):
    """Clip a convex polygon by side * (height - z) >= 0."""
    if not vertices:
        return []
    result = []
    p = vertices[-1]
    dp = side * (p[2] - z)
    for q in vertices:
        dq = side * (q[2] - z)
        if (dp < 0) != (dq < 0):
            result.append(p + (q - p) * (dp / (dp - dq)))
        if dq >= 0:
            result.append(q)
        p, dp = q, dq
    return result


def _overlap(vertices, half, radius):
    """Intersect a triangle with a solid, finite cylinder centered on the z axis.

    After axial clipping the projected polygon contains the axis, touches
    the disk at an edge, or is disjoint. In the disjoint case at least one
    edge separates the axis from the polygon. Check degenerate projections
    too, including an axis-parallel triangle projecting onto a segment.
    """
    points = _clip(_clip(list(vertices), -half, 1), half, -1)
    if not points:
        return False
    p = points[-1][:2]
    positive = negative = False
    for vertex in points:
        q = vertex[:2]
        edge = q - p
        length2 = edge @ edge
        u = min(1.0, max(0.0, -(p @ edge) / length2)) if length2 > 0 else 0.0
        closest = p + u * edge
        if closest @ closest <= radius * radius:
            return True
        cross = p[0] * q[1] - p[1] * q[0]
        positive |= cross > 0
        negative |= cross < 0
        p = q
    # All crosses zero means a collinear projection. The segment
    # distances above already include any point on the axis.
    return positive != negative


def _possible(tube, i, triangle, tol):
    # For each subarc enclose all of its cross sections by a chord-aligned
    # cylinder. Its radius increases by the sagitta. The end planes extend
    # by at most a sin(half angle) to cover each tilted circular rim.
    curvature = np.linalg.norm(tube.curvature[i])
    if curvature:
        # A bend has no sagitta out of its plane. A parallel sheet just
        # above the wire can otherwise force every subarc to be refined.
        v, w = tube.curvature[i] / curvature
        binormal = v * tube.e2[i] - w * tube.e1[i]
        heights = (triangle - tube.origin[i]) @ binormal
        if heights.min() > tube.a + tol or heights.max() < -tube.a - tol:
            return False
    stack = [(0.5, 0.5, 0)]
    while stack:
        mid, step, depth = stack.pop()
        p, t, e, f = tube.frame(i, mid)
        length = tube.length[i] * step
        angle = length * curvature
        sag = 2 * sin(angle / 2) ** 2 / curvature if curvature else 0.0
        half = length + tube.a * sin(angle) + tol
        # The circle bows away from its chord toward the outside of the
        # bend. Project onto axes through the midpoint of the chord.
        if curvature:
            v, w = tube.curvature[i]
            p = p + sag * ((v / curvature) * e + (w / curvature) * f)
        local = (triangle - p) @ np.stack([e, f, t], axis=1)
        if not _overlap(local, half, tube.a + sag + tol):
            continue
        if not curvature or length <= tol or depth == 40:
            return True
        step /= 2
        stack.extend([(mid - step, step, depth + 1), (mid + step, step, depth + 1)])
    return False


def check_surface(tube, surface, offset, *, closed=False):
    """Translate a flat-element mesh by offset relative to a fixed tube."""
    if not isinstance(closed, (bool, np.bool_)):
        raise ValueError("closed must be a boolean")
    delta = mesh.coordinates(offset, name="relative translation")
    if delta.shape != (3,):
        raise ValueError("relative translation must have shape (3,)")
    with np.errstate(over="ignore"):
        triangles = surface.xyz + delta
    if not np.isfinite(triangles).all():
        raise ValueError("invalid translated coordinates")
    scale = max(
        np.abs(tube.origin).max(), tube.a, tube.length.max(), abs(triangles).max(), abs(delta).max()
    )
    tol = 256 * np.finfo(float).eps * scale
    radii = np.full(tube.panels, tube.a + tol)
    # Chord error <= curvature * panel_length^2 / 8. This inexpensive
    # enclosure culls distant panels before doing any clipping.
    radii += (np.linalg.norm(tube.curvature, axis=1) * tube.length) * tube.length / 8
    end = tube.frame(np.arange(tube.panels), 1)[0]
    lo = np.minimum(tube.origin, end) - radii[:, None]
    hi = np.maximum(tube.origin, end) + radii[:, None]
    first = triangles.min(1)
    last = triangles.max(1)
    if (first.min(0) > hi.max(0)).any() or (last.max(0) < lo.min(0)).any():
        return
    for i in range(tube.panels):
        candidates = np.all((first <= hi[i]) & (last >= lo[i]), axis=1)
        for j in np.flatnonzero(candidates):
            if _possible(tube, i, triangles[j], tol):
                raise ValueError(f"tube panel {i} and triangle {j} touch or intersect")
    if closed and mesh._inside(tube.origin[0], triangles):
        raise ValueError("tube lies inside the dielectric. Positive air clearance is required")


def check_box(tube, offset, half):
    """Require the entire measurement shell to lie in air."""
    h = mesh.coordinates(half, name="flux half-width")
    if h.shape or h <= 0:
        raise ValueError("flux half-width must be a positive scalar")
    shell = solid.cube((0, 0, 0), 2 * h.item(), 1)
    # Convert unsigned coordinates to real metres before reversing the shift.
    check_surface(tube, shell, -mesh.coordinates(offset, name="relative translation"))
