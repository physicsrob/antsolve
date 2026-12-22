"""Open polygonal conductors with a continuous, axially driven span."""

from math import hypot
from numbers import Integral

import numpy as np

from . import mesh
from .types import Port


def _rings(length, span, arm_count, drive_count):
    """Axial distances from the center with exact cuts at both feed edges."""
    # Grade toward both ends of each arm. The feed itself has uniform intervals.
    fraction = np.sin(np.linspace(0, np.pi / 2, arm_count + 1)[1:]) ** 2
    arm = 0.5 * (span + (length - span) * fraction)
    central = np.linspace(-0.5 * span, 0.5 * span, drive_count + 1)
    return np.concatenate((-arm[::-1], central, arm))


def _polygon(axis, radius, around):
    """Offsets to the vertices of an inscribed polygon, in positive azimuth."""
    # Project the least aligned Cartesian direction into the transverse plane.
    i = np.argmin(np.abs(axis))
    first = np.eye(3)[i] - axis[i] * axis
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    angle = 2 * np.pi * np.arange(around)[:, None] / around
    return radius * (np.cos(angle) * first + np.sin(angle) * second)


def _triangles(bands, around):
    """Two outward triangles in each sector, with a common diagonal convention."""
    a = np.arange(bands * around, dtype=np.int64).reshape(bands, around)
    b = np.roll(a, -1, axis=1)
    quads = np.stack((a, b, b + around, a + around), axis=-1)
    return quads[..., [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)


def dipole(start, end, radius, span, *, around=8, level=1) -> Port:
    """A straight open tube with a centered voltage rise toward the end.

    All dimensions are fixed in metres. The endpoints are the centers of
    the open rims. The polygon vertices lie at the specified radius. The
    impressed field integrates to 1 V peak along the central span of
    uninterrupted metal. The same drive vector tests the mean axial current.

    Each level multiplies the base counts of 12, 2 and 12 axial intervals.
    Increasing around changes both the polygon and the current resolution.
    Vertices run around each ring in turn from start to end, with the first
    along the projection of the least aligned Cartesian axis (x first on ties).
    """
    for value, name, minimum in ((around, "around", 3), (level, "level", 1)):
        if not isinstance(value, Integral) or isinstance(value, bool) or value < minimum:
            raise ValueError(f"{name} must be an integer of at least {minimum}")
    around, level = int(around), int(level)
    arm_count, drive_count = 12 * level, 2 * level
    bands = 2 * arm_count + drive_count
    mesh.check_size(2 * around * bands)

    a = mesh.coordinates(start, name="start")
    b = mesh.coordinates(end, name="end")
    if a.shape != (3,) or b.shape != (3,):
        raise ValueError("start and end must each have three coordinates")
    radius = mesh.coordinates(radius, name="radius")
    span = mesh.coordinates(span, name="span")
    if radius.ndim or span.ndim or radius <= 0 or span <= 0:
        raise ValueError("radius and span must be positive scalars")
    radius, span = float(radius), float(span)
    with np.errstate(over="ignore"):
        delta = b - a
    length = hypot(*delta)
    if not np.isfinite(length) or length <= span:
        raise ValueError("tube length must be finite and greater than the driven span")

    axis = delta / length
    middle = a + 0.5 * delta
    s = _rings(length, span, arm_count, drive_count)
    centers = middle + s[:, None] * axis
    offsets = _polygon(axis, radius, around)
    points = (centers[:, None, :] + offsets).reshape(-1, 3)
    surface = mesh.surface(points, _triangles(bands, around))

    drive = np.zeros((bands, 2 * around, 3), dtype=np.float64)
    drive[arm_count : arm_count + drive_count] = axis / span
    drive.setflags(write=False)
    return Port(surface, drive.reshape(-1, 3))
