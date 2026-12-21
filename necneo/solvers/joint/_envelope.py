"""Air clearance at the outside of a flush, conformal tube jacket.

Only these geometric checks use detached radii. The metal geometry and
its current basis retain the original radius throughout the solve.
"""

from dataclasses import replace

import numpy as np
import torch

from . import _spectrum, clearance, mesh, round


def _value(x):
    return x.item() if isinstance(x, torch.Tensor) else x


def outer(tube, radius):
    """Reuse the physical path and both end planes at the outer radius."""
    if radius is None:
        return tube
    if not isinstance(tube, round.RoundTube):
        raise ValueError("a jacket requires a RoundTube")
    b = round._number(_value(radius), "jacket outer radius")
    if b < tube.a:
        raise ValueError("jacket outer radius cannot be smaller than the metal radius")
    return tube if b == tube.a else replace(tube, a=b)


def check(metals, solids, shifts, radii, *, ground=False):
    """Check every jacket, including pairs with cached metal reactions."""
    bodies = list(metals) + list(solids)
    jackets = {}
    for i, (tube, radius) in enumerate(zip(metals, radii, strict=True)):
        shell = outer(tube, radius)
        if shell is not tube:
            # Includes bend regularity and non-adjacent section contact.
            round.validate(shell)
            bodies[i] = jackets[i] = shell
    if not jackets:
        return

    placements = np.array([[_value(x) for x in row] for row in shifts], dtype=np.float64)
    for i, shell in jackets.items():
        if ground:
            low, high = _spectrum._tube_bounds(shell)
            z = placements[i, 2]
            scale = max(shell.a, shell.length.max(), abs(z), abs(high[:, 2]).max())
            if low[:, 2].min() + z <= _spectrum._TOL * scale:
                raise ValueError("jacket needs positive clearance above ground z=0")
        for j, other in enumerate(bodies):
            if j <= i and j in jackets:
                continue
            offset = placements[j] - placements[i]
            if isinstance(other, round.RoundTube):
                round.check_separation(shell, other, offset)
            else:
                clearance.check_surface(shell, other, offset, closed=j >= len(metals))


def check_points(tube, radius, points):
    """Exclude the closed annulus, leaving the hollow bore and both ends open."""
    shell = outer(tube, radius)
    if shell is tube or not len(points):
        return
    bounds = np.stack(_spectrum._tube_bounds(shell), axis=1)
    tol = 256 * np.finfo(float).eps * max(shell.a, abs(bounds).max(), shell.length.max())
    for i, j in mesh._pairs(bounds, points[:, None], tol):
        p = points[j] - tube.origin[i]
        x = (p * tube.tangent[i]).sum(axis=1)
        # Test both end planes in metres. On the inside of a tight turn,
        # a tiny positional uncertainty can imply a large angular error.
        end, tangent, _, _ = tube.frame(i, 1)
        within = (x >= -tol) & (((points[j] - end) * tangent).sum(axis=1) <= tol)
        # Project onto the centerline. Scale the coordinates about each
        # bend center by curvature so even a nearly straight arc is stable.
        v, w = tube.curvature[i].T
        k = np.hypot(v, w)
        normal = v[:, None] * tube.e1[i] + w[:, None] * tube.e2[i]
        angle = np.arctan2(k * x, 1 - (p * normal).sum(axis=1))
        s = np.divide(angle, k, out=x.copy(), where=k > 0)
        center = tube.frame(i, (s / tube.length[i]).clip(0, 1))[0]
        rho = np.linalg.norm(points[j] - center, axis=1)
        if (within & (rho >= tube.a - tol) & (rho <= shell.a + tol)).any():
            raise ValueError("observation on or inside a dielectric jacket")
