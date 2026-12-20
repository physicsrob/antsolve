"""Surface current bases on two closed rods and a detached dielectric collar."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy.sparse import csr_matrix


ETA = 376.73
K = 2 * pi * 285e6 / 299.8e9  # radians per mm
GAP = 2.0
RADII = np.array([0.25, 0.5, 0.75])
EPSILON = 2 - 0.1j


@dataclass(frozen=True)
class Resolution:
    rim: float = 0.003
    growth: float = 2.3
    axial: float = 20
    local: float = 0.125
    order: int = 16
    volume: int = 14


def paths(resolution):
    """Rod paths run from one disk center to the other. Collar is a loop."""
    m = resolution

    def half(length, initial, limit):
        d, steps = 0.0, [0.0]
        while length - d > 1.45 * initial:
            d += initial
            steps.append(d)
            initial = min(limit, initial * m.growth)
        return np.array(steps)

    def grid(a, b, left, right, limit):
        h = (b - a) / 2
        return np.r_[a + half(h, left, limit), a + h, b - half(h, right, limit)[::-1]]

    rim = m.rim
    # Place vertices at each injection radius on both facing disks.
    radial = np.r_[0, RADII[:-1], grid(RADII[-1], 1.0, 0.09, rim, 0.1)]
    cap = grid(0.0, 1.0, 0.25, rim, 0.25)[::-1]
    z = np.r_[grid(GAP / 2, 2.0, rim, 0.04, m.local)[:-1], grid(2.0, 250.0, 0.04, rim, m.axial)]
    upper = np.column_stack(
        (
            np.r_[radial[:-1], np.ones_like(z), cap[1:]],
            np.r_[np.full(len(radial) - 1, GAP / 2), z, np.full(len(cap) - 1, 250.0)],
        )
    )
    radial = grid(1.05, 1.5, rim, rim, m.local)
    zi = np.r_[grid(0.0, 1.0, m.local, 0.03, m.local)[:-1], grid(1.0, 2.0, 0.03, rim, m.local)]
    zi = np.r_[-zi[:0:-1], zi]
    zo = grid(-2.0, 2.0, rim, rim, min(0.5, 3 * m.local))
    loop = np.column_stack(
        (
            np.r_[radial[:-1], np.full(len(zo) - 1, 1.5), radial[:0:-1], np.full(len(zi), 1.05)],
            np.r_[np.full(len(radial) - 1, -2.0), zo[:-1], np.full(len(radial) - 1, 2.0), zi[::-1]],
        )
    )
    return upper, upper * [1, -1], loop


def quadratic(x):
    """Flux along a meridian. The bubble is zero at both panel ends."""
    return np.column_stack((1 - x, x, 4 * x * (1 - x)))


def linear(x):
    return np.column_stack((1 - x, x))


class Geometry:
    def __init__(self, resolution):
        self.resolution = resolution
        curves = paths(resolution)
        self.start = np.concatenate([c[:-1] for c in curves])
        delta = np.concatenate([np.diff(c, axis=0) for c in curves])
        self.length = np.linalg.norm(delta, axis=1)
        self.tangent = delta / self.length[:, None]
        self.count = n = len(delta)
        self.collar = n - len(curves[-1]) + 1
        self.metal_count = 2 * self.collar - 2
        self.unknowns = self.metal_count + 4 * (n - self.collar)
        self.size = self.unknowns + len(RADII)

        # Each row maps global unknowns to one coefficient of a local basis.
        # J and M include panel length. Scalar charge uses d(flux)/dt.
        J = np.zeros((n, 3, self.size))
        M = np.zeros((n, 2, self.size))
        D = np.zeros_like(M)
        j = first = 0
        for c in curves:
            panels = len(c) - 1
            closed = j == self.collar
            nodes = first + np.arange(panels + 1)
            if closed:
                nodes[-1] = first
            else:
                nodes -= 1
            bubbles = first + panels - int(not closed)
            for i in range(panels):
                p = j + i
                if i or closed:
                    J[p, 0, nodes[i]] = 1
                if i + 1 < panels or closed:
                    J[p, 1, nodes[i + 1]] = 1
                J[p, 2, bubbles + i] = 1
                if closed:
                    label = bubbles + panels + 2 * i
                    M[p, 0, label] = M[p, 1, label + 1] = 1
            j += panels
            first = bubbles + panels
        D[:, 0] = J[:, 1] - J[:, 0] + 4 * J[:, 2]
        D[:, 1] = J[:, 1] - J[:, 0] - 4 * J[:, 2]

        # The physical source ends on the PEC disks. Its divergence has
        # density -2r/b² on the upper face, +2r/b² on the lower one.
        # These functions are exactly linear on each panel of the common mesh.
        for q, b in enumerate(RADII):
            face = (abs(self.start[:, 1]) == GAP / 2) & (self.start[:, 0] < b)
            r = self.start[face, 0, None] + self.length[face, None] * np.array([0, 1])
            D[face, :, self.unknowns + q] = (
                -np.sign(self.start[face, 1, None]) * 2 * r * self.length[face, None] / b**2
            )
        self.J = csr_matrix((J * self.length[:, None, None]).reshape(3 * n, -1))
        self.M = csr_matrix((M * self.length[:, None, None]).reshape(2 * n, -1))
        self.D = csr_matrix(D.reshape(2 * n, -1))

    def points(self, indices, t):
        step = self.length[indices, None] * t
        return self.start[indices, None] + step[..., None] * self.tangent[indices, None]
