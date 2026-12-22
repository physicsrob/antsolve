"""One passive homogeneous nonmagnetic body with an outward-oriented boundary."""

from math import pi, sqrt
from numbers import Integral

import numpy as np

from . import _loops, integrals, mesh
from .types import Surface


def matrix(
    surface: Surface,
    k: float,
    epsilon: complex,
    *,
    derivative: bool = False,
    order: int = 12,
    loop_correction: bool = False,
) -> np.ndarray:
    """Tangential PMCHWT operator or its derivative with respect to relative permittivity.

    Rows test E and ETA H. Unknowns are J and M/ETA, both in amperes per edge.
    Each medium contributes [[L, K], [-K, N]] in these units. The jumps cancel.
    Even in air the interface carries currents, and its material derivative
    contains the interior term once.

    On electrically small bodies, loop_correction removes quadrature error
    in the static magnetic coupling of vertex loops. The correction is
    independent of permittivity. The direct material partial is unchanged.
    """
    if not isinstance(derivative, (bool, np.bool_)):
        raise TypeError("derivative must be a boolean")
    if not isinstance(loop_correction, (bool, np.bool_)):
        raise TypeError("loop_correction must be a boolean")
    if getattr(epsilon, "requires_grad", False):
        raise ValueError("use gradients.dielectric for a live permittivity")
    eps = np.asarray(epsilon)
    if eps.ndim != 0 or eps.dtype.kind not in "fiuc":
        raise ValueError("expected one scalar relative permittivity")
    value = complex(eps.item())
    if not np.isfinite(value) or value.real <= 0 or value.imag > 0:
        raise ValueError("expected passive relative permittivity with positive real part")
    if loop_correction:
        surface = mesh.snapshot(surface, closed=True)
    interior, static = integrals._assemble(
        surface,
        k,
        epsilon=value,
        dielectric=True,
        derivative=bool(derivative),
        order=order,
        loops=loop_correction and not derivative,
    )
    if derivative:
        return interior
    if value == 1:
        interior *= 2
    else:
        interior += integrals.self_matrix(surface, k, epsilon=1.0, dielectric=True, order=order)
    if loop_correction:
        _loops.correct(surface, interior, static)
    return interior


def _geometry(center, size, count, faces_per_cell):
    if not isinstance(count, Integral) or isinstance(count, bool) or count <= 0:
        raise ValueError("subdivision count must be a positive integer")
    count = int(count)
    mesh.check_size(faces_per_cell * count**2)
    location = mesh.coordinates(center, name="center")
    if location.shape != (3,):
        raise ValueError("center must be a Cartesian point")
    length = mesh.coordinates(size, name="length")
    if length.ndim or length.item() <= 0:
        raise ValueError("length must be a positive scalar")
    return location, length.item(), count


def _box_grid(counts, offset=(0, 0, 0)):
    # Integer lattice indices join shared edges before scaling. Enumerate
    # only boundary cells, never a volume array of shape (nx, ny, nz).
    nx, ny, nz = counts
    strides = ((ny + 1) * (nz + 1), nz + 1, 1)
    faces = []
    for axis, count in enumerate(counts):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        i, j = np.indices((counts[u], counts[v]))
        du, dv = strides[u], strides[v]
        base = i * du + j * dv
        flip = (i + j + offset[u] + offset[v]) % 2 == 1
        for height in (0, count):
            # Reverse the low face so both normals point out.
            offsets = (0, du, du + dv, dv) if height else (0, dv, du + dv, du)
            cells = (base + height * strides[axis])[..., None] + offsets
            cells[flip] = np.roll(cells[flip], -1, axis=-1)
            faces.append(cells.reshape(-1, 4))

    keys, indices = np.unique(np.concatenate(faces), return_inverse=True)
    vertices = np.column_stack(np.unravel_index(keys, (nx + 1, ny + 1, nz + 1)))
    triangles = indices.reshape(-1, 4)[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    return vertices, triangles


def _box(center, size, counts):
    vertices, triangles = _box_grid(counts)
    return mesh.surface(center + size * (vertices / counts - 0.5), triangles, closed=True)


def cube(center, side: float, divisions: int) -> Surface:
    """Axis-aligned cube with alternating diagonals and shared vertices at seams."""
    center, side, n = _geometry(center, side, divisions, 12)
    return _box(center, side, (n, n, n))


def box(center, size, divisions) -> Surface:
    """Closed rectangular boundary with outward normals and alternating diagonals.

    Give the center and three full side lengths in metres, then the number
    of equal intervals per side. All triples follow x, y, z order. Choose
    counts that keep physical cell widths comparable across axes.
    """
    try:
        nx, ny, nz = divisions
    except (ValueError, TypeError):
        raise ValueError("divisions must contain three positive integers") from None
    if any(not isinstance(n, Integral) or isinstance(n, bool) or n <= 0 for n in (nx, ny, nz)):
        raise ValueError("divisions must contain three positive integers")
    # NumPy scalar products can wrap before the allocation guard.
    nx, ny, nz = int(nx), int(ny), int(nz)
    mesh.check_size(4 * (nx * ny + ny * nz + nz * nx))
    center = mesh.coordinates(center, name="center")
    size = mesh.coordinates(size, name="size")
    if center.shape != (3,):
        raise ValueError("center must be a Cartesian point")
    if size.shape != (3,) or (size <= 0).any():
        raise ValueError("size must contain three positive side lengths")
    with np.errstate(over="ignore"):
        bounds = np.abs(center) + size / 2
    if not np.isfinite(bounds).all() or (bounds <= np.abs(center)).any():
        raise ValueError("box sides must be finite and resolvable at the given center")
    return _box(center, size, (nx, ny, nz))


def _icosahedron():
    phi = (1 + sqrt(5)) / 2
    vertices = np.array(
        [np.roll([0, i, j * phi], a) for a in range(3) for i in (-1, 1) for j in (-1, 1)]
    )
    faces = np.array(
        [
            (0, 4, 2),
            (0, 2, 5),
            (0, 8, 4),
            (0, 5, 10),
            (0, 10, 8),
            (1, 3, 6),
            (1, 7, 3),
            (1, 6, 8),
            (1, 10, 7),
            (1, 8, 10),
            (2, 4, 9),
            (2, 11, 5),
            (2, 9, 11),
            (3, 9, 6),
            (3, 7, 11),
            (3, 11, 9),
            (4, 8, 6),
            (4, 6, 9),
            (5, 7, 10),
            (5, 11, 7),
        ]
    )
    return vertices, faces


def sphere(center, radius: float, level: int, *, match_volume: bool = False) -> Surface:
    """Subdivide each icosahedron edge into level pieces, then project radially.

    By default the vertices lie on the sphere. Matching the volume makes the
    polyhedron enclose the same volume as the sphere, moving its vertices
    slightly beyond the specified radius.
    """
    center, radius, n = _geometry(center, radius, level, 20)
    if not isinstance(match_volume, (bool, np.bool_)):
        raise TypeError("match_volume must be a boolean")
    vertices, faces = _icosahedron()
    i, j = np.tril_indices(n + 1)
    # Barycentric weights with respect to all twelve original vertices identify
    # each new point uniquely, including points shared by two or five faces.
    weights = np.stack((n - i, i - j, j), axis=1).astype(np.int32)
    keys = weights @ np.eye(12, dtype=np.int32)[faces]
    unique, labels = np.unique(keys.reshape(-1, 12), axis=0, return_inverse=True)
    points = unique @ vertices
    points /= np.linalg.norm(points, axis=1, keepdims=True)

    # Each lattice strip connects a row of r points to the next row of r+1.
    top = np.arange(len(i))[i < n]
    lower = top + i[top] + 1
    down = np.stack((top, lower, lower + 1), axis=1)
    inside = j[top] < i[top]
    up = np.stack((top[inside], lower[inside] + 1, top[inside] + 1), axis=1)
    triangles = labels.reshape(20, -1)[:, np.vstack((down, up))].reshape(-1, 3)
    if match_volume:
        a, b, c = points[triangles].transpose(1, 0, 2)
        volume = np.sum(a * np.cross(b, c)) / 6
        radius *= np.cbrt(4 * pi / (3 * volume))
    return mesh.surface(center + radius * points, triangles, closed=True)
