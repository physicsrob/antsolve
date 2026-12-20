"""A square tiled by strips parallel to the oblique wire."""

from dataclasses import dataclass

import numpy as np

from ...bends.facets import Mesh

CENTER = np.array([0.0, 0.18, 0.0])
ALONG = np.array([0.0, 0.6, 0.8])
ACROSS = np.array([0.0, 0.8, -0.6])
GAP = 0.035


@dataclass(frozen=True)
class Grid:
    across: int = 5  # Intervals from the wire to 60 mm on each side
    along: float = 0.024  # Maximum axial step in that strip
    rim: bool = True  # Split the outermost intervals again
    outer: int = 8  # Intervals in the widest region away from the wire

    def cuts(self):
        # The four corners have transverse coordinates -494, -194, -94, 206 mm.
        mm = np.r_[
            np.linspace(-494, -194, self.outer + 1),
            -156, -122, -94, -74,
            np.linspace(-60, 60, 2 * self.across + 1),
            74, 94, 120, 154, 184, 206,
        ]
        return mm * 1e-3

    def stations(self, u):
        # Clip CENTER + u ACROSS + s ALONG against both y and z limits.
        y, z = (CENTER + u * ACROSS)[1:]
        low = max((-0.25 - y) / 0.6, (-0.25 - z) / 0.8)
        high = min((0.25 - y) / 0.6, (0.25 - z) / 0.8)
        if high - low < 1e-12:
            return np.array([low])
        step = np.interp(abs(u), [0.060, 0.155], [self.along, 0.040])
        a = np.linspace(low, high, 1 + int(np.ceil((high - low) / step)))
        # Keep interior points fixed when changing the rim.
        h = a[1] - a[0]
        b = np.array([0.12, 0.45] if self.rim else [0.45]) * h
        return np.r_[low, low + b, a[1:-1], high - b[::-1], high]

    def mesh(self):
        # Advance along whichever column has the earlier next interval midpoint.
        # Each new triangle has a +x normal. A single vertex closes each end.
        points, triangles = [], []
        previous = None
        for u in self.cuts():
            s = self.stations(u)
            start = len(points)
            points.extend(CENTER + [-GAP, 0, 0] + u * ACROSS + s[:, None] * ALONG)
            if previous is not None:
                i, j = start - len(previous), start
                left = previous[1:] + previous[:-1]
                right = s[1:] + s[:-1]
                for side in np.argsort(np.r_[left, right], kind="stable"):
                    if side < len(left):
                        triangles.append((i, j, i + 1))
                        i += 1
                    else:
                        triangles.append((i, j, j + 1))
                        j += 1
            previous = s
        return Mesh(np.asarray(points), np.asarray(triangles), np.zeros((len(triangles), 3)))
