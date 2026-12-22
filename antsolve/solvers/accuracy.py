"""Recognizable limits of the wire and patch models used by Antsolve."""

import math
import warnings

import numpy as np
import torch

from ..design.physical import PerfectGround


class AccuracyWarning(UserWarning):
    """A known modeling limit applies even if mesh refinement appears converged."""


# A modeling warning for facing runs, including small angular misalignments.
# A five-degree screen excludes crossing directions even on very short legs.
_FACING_COSINE = math.cos(math.radians(5))


def _close_parallel(wires):
    """Find facing runs on separate axes, independent of segmentation or orientation."""
    n = len(wires.ends)
    if n < 2:
        return None
    points = torch.stack(wires.points_m).detach()
    start, stop = points.new_tensor(wires.ends, dtype=torch.long).T
    radii = torch.stack(wires.radii_m).detach()
    a, b = points[start], points[stop]
    center = (a + b) / 2
    length = (b - a).norm(dim=1)
    unit = (b - a) / length[:, None]
    ids = torch.arange(n, device=points.device)
    # Tile long polygonal curves. Use the actual physical legs, before
    # inserting additional knots or resolving voltage intervals.
    for left in ids.split(max(1, 65536 // n)):
        cosine = unit[left] @ unit.T
        ii, j = torch.where((left[:, None] < ids) & (cosine.abs() >= _FACING_COSINE))
        if not len(j):
            continue
        i = left[ii]
        # Sharing one endpoint defines a joint. Sharing both is duplicate metal.
        linked_a = (start[i] == start[j]) | (start[i] == stop[j])
        linked_b = (stop[i] == start[j]) | (stop[i] == stop[j])
        joint = linked_a ^ linked_b

        # Check longitudinal overlap on both legs. A projection onto
        # just one axis can falsely overlap the ends of tilted wires.
        dot = cosine[ii, j]
        u = unit[i]
        v = torch.where((dot < 0)[:, None], -unit[j], unit[j])
        delta = center[j] - center[i]
        x = (delta * u).sum(1)
        y = (delta * v).sum(1)
        overlap = (x.abs() < (0.5 - 1e-12) * (length[i] + dot.abs() * length[j])) & (
            y.abs() < (0.5 - 1e-12) * (length[j] + dot.abs() * length[i])
        )

        # Project onto the bisector (u + v) / (1 + u.v). It has unit
        # projection on each leg, so both lengths retain their scale.
        shift = (x + y) / (1 + dot.abs())
        lo = torch.maximum(-length[i] / 2, shift - length[j] / 2)
        hi = torch.minimum(length[i] / 2, shift + length[j] / 2)

        # A norm of affine separation is convex. Both ends below the
        # threshold guarantee that the entire common run is close.
        offset = delta - shift[:, None] * v
        gap_lo = (offset + lo[:, None] * (v - u)).norm(dim=1)
        gap_hi = (offset + hi[:, None] * (v - u)).norm(dim=1)
        close = ~joint & overlap & (torch.maximum(gap_lo, gap_hi) < 4 * (radii[i] + radii[j]))
        if close.any():
            first = torch.where(close)[0][0]
            return i[first].item() + 1, j[first].item() + 1
    return None


def _closed_surface(patches, ground):
    """Necessary area and first-moment identities for an outward closed boundary.

    Apply the divergence theorem to constant and linear fields. The patch
    centroid integrates these exactly on planar faces. Allow for rounded
    deck coordinates and angles. Passing the test cannot establish closure.
    """
    centers = np.array([p.center for p in patches], dtype=np.float64)
    normals = np.array([p.normal for p in patches], dtype=np.float64)
    area = np.array([p.area for p in patches], dtype=np.float64)
    vectors = normals * area[:, None]
    if isinstance(ground, PerfectGround):
        # The image completes a box resting on the plane.
        flip = np.array([1.0, 1.0, -1.0])
        centers = np.concatenate((centers, centers * flip))
        vectors = np.concatenate((vectors, vectors * flip))
    tolerance = 1e-6 * np.linalg.norm(vectors, axis=1).sum()
    if np.linalg.norm(vectors.sum(axis=0)) > tolerance:
        return False
    offsets = centers - centers.mean(axis=0)
    moments = offsets.T @ vectors
    volume = np.trace(moments) / 3
    scale = np.linalg.norm(offsets, axis=1).max()
    return volume > 0 and np.linalg.norm(moments - np.eye(3) * volume) <= tolerance * scale


def check(wires, conditions):
    """Issue each diagnostic before the caller commits to a factorization."""
    if conditions.patches and not _closed_surface(conditions.patches, conditions.ground):
        warnings.warn(
            "The surface patches fail a closure check. The patch equation requires a closed "
            "body with outward normals and nonzero volume. A single sheet can violate power "
            "conservation. Check the geometry or use a wire grid for a thin reflector.",
            AccuracyWarning,
            stacklevel=3,
        )
    if conditions.patch_connections:
        warnings.warn(
            "A wire terminates on a surface patch. Contact currents can bias impedance and "
            "power by several percent. Refine the surface and wire separately and check power.",
            AccuracyWarning,
            stacklevel=3,
        )
    pair = _close_parallel(wires)
    if pair:
        i, j = pair
        warnings.warn(
            f"Parallel or nearly parallel wire spans {i} and {j} are closer than four times "
            "the sum of their radii. The wire model cannot resolve current crowding around "
            "the circumference. Check the line impedance independently before relying on the result.",
            AccuracyWarning,
            stacklevel=3,
        )
