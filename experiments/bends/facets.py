"""Independent polygonal sheets for the straight, rounded and three-way controls."""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np

X, Y, Z = np.eye(3)


@dataclass(frozen=True)
class Mesh:
    points: np.ndarray  # Cartesian vertices in m
    triangles: np.ndarray  # outward, zero-based vertex indices
    drive: np.ndarray  # one impressed field in V/m per triangle
    hz: int = 299_792_458


class _Sheet:
    def __init__(self, level, around, flip, checker):
        if level < 1 or around < 4 or around % 4:
            raise ValueError("use a positive level and a multiple of four sides")
        self.level = level
        self.flip = flip
        self.checker = checker
        self.around = around
        angle = 2 * pi * np.arange(around) / around
        self.c = np.cos(angle)[:, None]
        self.s = np.sin(angle)[:, None]
        self.sections = []

    def ring(self, center, axis, radius=0.001):
        # All centerlines lie in the xz plane. This frame has axis × normal = Y.
        return center + radius * (self.c * np.cross(Y, axis) + self.s * Y)

    def line(self, first, last, count, *, graded=False, field=0 * X):
        u = np.linspace(0, 1, count * self.level + 1)[:, None, None]
        if graded:
            u = np.sin((pi / 2) * u) ** 2
        self.sections.append(((1 - u) * first + u * last, field))

    def finish(self):
        n = self.around
        points, triangles, fields = [], [], []
        offset = 0
        band = 0
        for rings, field in self.sections:
            points.append(rings.reshape(-1, 3))
            # Traverse azimuth first and then arclength for the outward normal.
            left = np.arange((len(rings) - 1) * n).reshape(-1, n) + offset
            right = np.roll(left, -1, axis=1)
            quads = np.stack((left, right, right + n, left + n), axis=2).reshape(-1, 4)
            swap = np.full(left.shape, self.flip, dtype=bool)
            if self.checker:
                i, j = np.indices(left.shape)
                swap ^= (band + i + j) % 2 == 1
            band += len(left)
            quads[swap.ravel()] = np.roll(quads[swap.ravel()], -1, axis=1)
            triangles.append(quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3))
            fields.append(np.broadcast_to(field, (len(triangles[-1]), 3)))
            offset += len(points[-1])

        # Use a key only to weld matching rims. Keep the unrounded coordinates.
        xyz = np.vstack(points)
        _, first, index = np.unique(xyz.round(14), axis=0, return_inverse=True, return_index=True)
        return Mesh(xyz[first], index.ravel()[np.vstack(triangles)], np.vstack(fields))


def straight(level=1, around=8, *, flip=False, checker=False):
    """Half-metre dipole along +z with a centered 0.5/21 m drive."""
    sheet = _Sheet(level, around, flip, checker)
    width = 0.5 / 21
    a, b, c, d = [sheet.ring(z * Z, Z) for z in (-0.25, -width / 2, width / 2, 0.25)]
    sheet.line(a, b, 12, graded=True)
    sheet.line(b, c, 2, field=Z / width)
    sheet.line(c, d, 12, graded=True)
    return sheet.finish()


def bend(level=1, around=8, *, flip=False, checker=False):
    """Quarter-circle centerline tangent to +z and +x. The drive stays straight."""
    sheet = _Sheet(level, around, flip, checker)
    radius = 0.010
    a, b, c, d = [sheet.ring(z * Z, Z) for z in (-0.25, -0.050, -0.025, -radius)]
    sheet.line(a, b, 10, graded=True)
    sheet.line(b, c, 2, field=Z / 0.025)
    sheet.line(c, d, 2)
    angles = np.linspace(0, pi / 2, 4 * level + 1)
    axis = np.sin(angles)[:, None, None] * X + np.cos(angles)[:, None, None] * Z
    center = radius * (X - Z - np.cross(Y, axis))
    sheet.sections.append((sheet.ring(center, axis), 0 * X))
    sheet.line(sheet.ring(radius * X, X), sheet.ring(0.25 * X, X), 10, graded=True)
    return sheet.finish()


def _seam(rim, node, t, others):
    """Trim the outgoing cylinder to points whose axial projection is greatest."""
    # For x = node + rho + s t, require s >= (x-node)·v for each neighboring
    # outgoing axis v. On each half-rim just one bisector supplies the cut.
    distance = np.maximum.reduce([((rim - node) @ v) / (1 - t @ v) for v in others])
    return rim + distance[:, None] * t


def fan(level=1, around=8, *, flip=False, checker=False):
    """Two three-way unions on the fan_60 axes. Drive the central 10 mm along +x."""
    sheet = _Sheet(level, around, flip, checker)
    radius = 0.0005
    for side in (-1, 1):
        node = side * 0.010 * X
        main = side * X
        branch = 0.5 * main + sqrt(3) / 2 * Z
        bridge = -main
        rim = _seam(sheet.ring(node, X, radius), node, bridge, (main, branch))
        edge = sheet.ring(side * 0.005 * X, X, radius)
        if side < 0:
            sheet.line(rim, edge, 2)
        else:
            sheet.line(edge, rim, 2)
        for t, other, length, count in ((main, branch, 0.240, 10), (branch, main, 0.115, 6)):
            cut = _seam(sheet.ring(node, t, radius), node, t, (other, bridge))
            start = sheet.ring(node + 0.0015 * t, t, radius)
            sheet.line(cut, start, 1)
            sheet.line(start, sheet.ring(node + length * t, t, radius), count, graded=True)
    sheet.line(
        sheet.ring(-0.005 * X, X, radius), sheet.ring(0.005 * X, X, radius), 2, field=X / 0.010
    )
    return sheet.finish()
