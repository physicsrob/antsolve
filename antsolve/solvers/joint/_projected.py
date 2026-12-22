"""Represent the leading moments of the jacket current on the metal tube."""

from math import tan

import numpy as np
import torch

from . import _polarization


def _end(length, curvature):
    """Replace an endpoint hat by a bubble and a transverse current.

    Resolve the tangent along and normal to the midpoint tangent. The
    two integrals to match are those of (1-u) times cos and sin of
    2x(u-1/2), where x is half the turn. The bubble gives the even
    part and a constant first harmonic of divergence gives the odd part.
    Reversing the end changes only the sign of the latter.
    """
    x = 0.5 * length * np.linalg.norm(curvature)
    if x < 0.05:
        z = x * x
        ratio = 1 / 3 + z * (1 / 45 + z * (2 / 945 + z / 4725))
    else:
        ratio = (1 / x - 1 / tan(x)) / x
    return 1 / (4 * ratio), (0.5 * length * ratio) * curvature


def current(tube, k, outer, trace):
    """Map polarization coefficients to a round current representing kP.

    Retain the axial mean and the first angular moments. The latter
    also supply the curvature term in the integral of axial current.
    Direct charge reactions retain the complete trace, including modes
    above one and any annular ends.
    """
    n, p = tube.panels, 2 * tube.m + 1
    count = trace.shape[1]
    ka = k * tube.a
    values = np.zeros((tube.n, count))
    local = _polarization._indices(tube)
    # Each shared ring is the right endpoint of the panel with the
    # same index. A closed path includes the last panel's endpoint.
    nodes = np.arange(tube.rings * p).reshape(tube.rings, p)
    axial = local[: tube.rings, 3 * p : 4 * p]
    values[nodes[:, 0], axial[:, 0]] = ka
    bubbles = np.arange(tube.n - n, tube.n)
    values[bubbles, local[:, 4 * p]] = ka

    # The metal basis has zero end flux. Only the first radial profile
    # has nonzero axial integral. Both ends can lie on the same panel.
    if not tube.closed:
        rims = _polarization._rims(count)[:, 0]
        for panel, col, sign in ((0, rims[0], 1), (n - 1, rims[1], -1)):
            weight = 0.75
            if tube.m:
                weight, transverse = _end(tube.length[panel], tube.curvature[panel])
                start = (tube.rings + panel) * p + 1
                values[start : start + 2, col] = sign * transverse
            values[bubbles[panel], col] = ka * weight

    result = torch.from_numpy(values)
    if not tube.m:
        return result

    # Mean of r/a with radial weight dη = 2r dr/(b²-a²).
    d = outer / tube.a
    radius = (2 / 3) * (d + 1 / (d + 1))
    index = (torch.from_numpy(nodes[:, 1:3]), torch.from_numpy(axial[:, 1:3]))
    result = result.index_put(index, (ka * radius).expand(tube.rings, 2))

    # The angular current rows prescribe divergence/k directly.
    # Matching the dipole requires a D₁ = −a T_inner,1 − b T_outer,1.
    width = n * (p + 1)
    sides = trace[: 2 * width].reshape(2, n, p + 1, count)
    dipole = -sides[0, :, 1:3] - d * sides[1, :, 1:3]
    rows = (tube.rings + np.arange(n)[:, None]) * p + np.array([1, 2])
    return result.index_add(0, torch.from_numpy(rows.ravel()), dipole.flatten(0, 1))
