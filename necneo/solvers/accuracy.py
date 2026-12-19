"""Recognizable limits of the wire and patch models used by Modern."""

import warnings

import numpy as np
import torch

from ..design.physical import PerfectGround


class AccuracyWarning(UserWarning):
    """A known modeling limit applies even if mesh refinement appears converged."""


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
        ii, j = torch.where((left[:, None] < ids) & (cosine.abs() >= 1 - 1e-12))
        if not len(j):
            continue
        i = left[ii]
        delta = center[i] - center[j]
        axial = (delta * unit[i]).sum(1)
        distance = (delta - axial[:, None] * unit[i]).norm(dim=1)
        overlap = axial.abs() < (0.5 - 1e-12) * (length[i] + length[j])
        close = overlap & (distance < 4 * (radii[i] + radii[j]))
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
            f"Parallel wire spans {i} and {j} are closer than four times the sum of their "
            "radii. The wire model cannot resolve current crowding around the circumference. "
            "Check the line impedance independently before relying on the result.",
            AccuracyWarning,
            stacklevel=3,
        )
