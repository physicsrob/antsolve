"""Electric field equation and voltage testing on open perfect conductors."""

from numbers import Integral

import numpy as np

from . import mesh
from .types import Port, Surface


def matrix(surface: Surface, k: float, *, order: int = 12) -> np.ndarray:
    """Negative tangential electric field tested on signed edge currents, in ohms."""
    from .integrals import self_matrix

    return self_matrix(surface, k, order=order)


def drive(port: Port) -> np.ndarray:
    """Test a piecewise constant field for a one-volt rise on this metal.

    The resulting real weights also measure feed current by reaction with
    the solved edge fluxes. No current crosses an unpaired boundary edge.
    """
    surface = port.surface
    field = mesh.coordinates(port.drive, name="drive")
    labels = surface.mapping
    if labels.shape != surface.triangles.shape or labels.dtype != np.int32:
        raise ValueError("expected a signed label per edge of each triangle")
    limit = labels.size // 2
    if labels.min(initial=0) < -limit or labels.max(initial=0) > limit:
        raise ValueError("edge index out of range")
    if field.shape != surface.triangles.shape:
        raise ValueError("expected a drive vector with three components on each triangle")
    # A unit outward edge flux has shape (r - opposite vertex)/(2 area).
    # Integrate at the centroid. Form local differences first so a rigid
    # translation does not contaminate the voltage on a very small panel.
    v = surface.xyz
    offsets = (np.roll(v, -1, axis=1) - v) + (np.roll(v, 1, axis=1) - v)
    local = np.einsum("ijk,ik->ij", offsets / 6, field)
    # Each shared edge receives exactly two contributions with opposite
    # signs. The zero bin contains the free boundaries and is discarded.
    values = np.bincount(np.abs(labels.ravel()), (np.sign(labels) * local).ravel())[1:]
    if not np.isfinite(values).all():
        raise ValueError("nonfinite tested voltage on conducting surface")
    return values


def sheet(center, side, cells, *, graded=True) -> Surface:
    """Square PEC reflector in the yz plane, facing +x.

    The fixed center and side length are in metres. Each side has `cells`
    intervals. Sine spacing places more of them near the rim. For a
    different orientation or local grading, pass vertices and triangles
    to mesh.surface directly.
    """
    if isinstance(cells, bool) or not isinstance(cells, Integral) or cells < 1:
        raise ValueError("cells must be a positive integer")
    n = int(cells)
    mesh.check_size(2 * n**2)
    if not isinstance(graded, (bool, np.bool_)):
        raise ValueError("graded must be a boolean")
    center = mesh.coordinates(center, name="center")
    if center.shape != (3,):
        raise ValueError("expected three coordinates for the sheet center")
    side = mesh.coordinates(side, name="side")
    if side.ndim != 0:
        raise ValueError("side must be a scalar in metres")
    side = side.item()
    if side <= 0:
        raise ValueError("side must be positive")

    t = np.linspace(-1, 1, n + 1)
    grid = 0.5 * side * (np.sin(0.5 * np.pi * t) if graded else t)
    y, z = np.meshgrid(grid, grid, indexing="ij")
    points = np.column_stack((np.zeros(y.size), y.ravel(), z.ravel())) + center
    i, j = np.indices((n, n)).reshape(2, -1)
    quads = ((n + 1) * i + j)[:, None] + np.array([0, n + 1, n + 2, 1])
    # Alternate diagonals, preserving both reflection symmetries for even n.
    swap = (i + j) % 2 == 0
    quads[swap] = np.roll(quads[swap], 1, axis=1)
    triangles = quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    return mesh.surface(points, triangles)
