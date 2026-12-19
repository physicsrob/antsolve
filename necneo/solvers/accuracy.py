"""Recognizable limits of the modern thin-wire approximation."""

import warnings

import torch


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


def check(wires, conditions):
    """Issue each diagnostic before the caller commits to a factorization."""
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
