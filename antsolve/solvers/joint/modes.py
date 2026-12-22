"""Restrict currents around a straight, regularly faceted dipole.

Each cross section, axial run and panel diagonal has its own angular
coefficients. Keeping only the mean still allows current to circulate
around each band. The lift applies to both sources and tests.
"""

from numbers import Integral

import numpy as np
import torch

from .tube import _triangles
from .types import Surface


def _rings(surface: Surface, around: int) -> np.ndarray:
    """One consistently oriented copy of each shared edge, in sector order."""
    if not isinstance(surface, Surface):
        raise TypeError("expected a tube surface")
    vertices = len(surface.points)
    if vertices < 2 * around or vertices % around:
        raise ValueError("expected complete vertex rings")
    bands = vertices // around - 1
    # The tube builder traverses azimuth first. Each band uses the same
    # diagonal. Alternating diagonals would break the rotation symmetry.
    if not np.array_equal(surface.triangles, _triangles(bands, around)):
        raise ValueError("expected the ordered triangles of a straight tube")

    # On a regular straight tube a one-sector rotation corresponds to a
    # cyclic permutation of fluxes. Connectivity alone permits a tapered,
    # bent or twisted mesh, for which the same interpretation would fail.
    rings = surface.points.reshape(-1, around, 3)
    offsets = rings - rings[0, 0]
    axis = offsets[-1, 0]
    length = np.linalg.norm(axis)
    if not np.isfinite(length) or length <= 0:
        raise ValueError("expected a nonzero tube length")
    axis = axis / length
    heights = offsets[:, 0] @ axis
    first = -offsets[0].mean(axis=0)
    radial = first - axis * (first @ axis)
    angles = np.arange(around)[:, None] * (2 * np.pi / around)
    pattern = (np.cos(angles) - 1) * radial + np.sin(angles) * np.cross(axis, radial)
    expected = heights[:, None, None] * axis + pattern
    tol = 128 * np.finfo(float).eps * np.max(np.abs(surface.points))
    if np.any(np.diff(heights) <= 0) or not np.allclose(offsets, expected, rtol=0, atol=tol):
        raise ValueError("expected a straight tube with regular aligned rings")

    # Opposite vertex 0 of triangle one crosses the next sector boundary.
    # Opposite vertex 1 crosses the diagonal. Triangle two's vertex 0
    # faces the next band or an open rim. The signs below refer to outward
    # flux on a single triangle, independent of global edge orientations.
    labels = surface.mapping.reshape(bands, around, 6)
    axial, diagonal, rim = labels[..., 0], labels[..., 1], labels[..., 3]
    rows = np.concatenate((axial, diagonal, rim[:-1]))
    # Surface validation already checked incidence. Every edge must
    # belong to exactly one of these families.
    if not np.array_equal(np.sort(np.abs(rows).ravel()), np.arange(1, rows.size + 1)):
        raise ValueError("inconsistent signed edges on tube")
    return rows


def projection(surface: Surface, around: int, order: int) -> torch.Tensor:
    """Return an orthonormal lift from angular modes to physical edge currents.

    Use after the solver checks mesh validity and dense memory requirements.
    For a tube built with `around` sides, order 0 repeats an oriented flux
    on every sector. Each further order adds a cosine and a sine. The full
    order (floor(around / 2)) returns the identity, including the unpaired
    Nyquist cosine for an even side count. This is an edge-space restriction
    on fixed metal, and does not change the radius, facets or axial cuts.

    For the complete system extend P by identity on all other objects,
    solve (P.T @ A @ P) y = P.T @ b and use x = P @ y for observations.
    The CPU float64 columns can be cast to the system's complex dtype.
    """
    if not isinstance(around, Integral) or isinstance(around, bool) or around < 3:
        raise ValueError("around must be an integer of at least three")
    if not isinstance(order, Integral) or isinstance(order, bool) or not 0 <= order <= around // 2:
        raise ValueError("order must be an integer from zero through floor(around / 2)")
    around, order = int(around), int(order)
    rows = _rings(surface, around)
    if order == around // 2:
        return torch.eye(rows.size, dtype=torch.float64, device="cpu")

    phase = 2 * np.pi / around * np.outer(np.arange(around), np.arange(1, order + 1))
    modes = np.empty((around, 2 * order + 1))
    modes[:, 0] = 1 / np.sqrt(around)
    modes[:, 1::2] = np.cos(phase) * np.sqrt(2 / around)
    modes[:, 2::2] = np.sin(phase) * np.sqrt(2 / around)
    columns = np.arange(len(rows) * modes.shape[1]).reshape(len(rows), 1, -1)
    lift = np.zeros((rows.size, columns.size))
    lift[np.abs(rows[..., None]) - 1, columns] = np.sign(rows[..., None]) * modes
    return torch.from_numpy(lift)
