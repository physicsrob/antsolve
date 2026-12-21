"""Meridian traces on air, dielectric and the metal joining both boundaries."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, eye, hstack, kron

from ...assembly.feed.geometry import GAP, RADII, Resolution

EPSILON = 2.3 - 0.05j
SOURCE = 1
RADIUS = 1.0
OUTER = 1.5
START = 3.0
STOP = 245.0
TIP = 250.0


def cuts(left, right, m, maximum, *, first=None):
    """Grade from either physical corner, retaining a uniform middle."""
    a, b = left, right
    lower, upper = [a], [b]
    dl, dr = (m.rim if first is None else first), m.rim
    while (dl < maximum or dr < maximum) and b - a > 1.5 * (dl + dr):
        a += dl
        b -= dr
        lower.append(a)
        upper.append(b)
        dl = min(maximum, m.growth * dl)
        dr = min(maximum, m.growth * dr)
    count = int(np.ceil((b - a) / maximum))
    return np.r_[lower[:-1], np.linspace(a, b, count + 1), upper[-2::-1]]


def at_z(r, z):
    return np.column_stack((r, np.full_like(r, z)))


def at_r(r, z):
    return np.column_stack((np.full_like(z, r), z))


def connect(*parts):
    return np.vstack([parts[0], *(p[1:] for p in parts[1:])])


def paths(m, coated):
    """Walk from the upper feed pole to the tip, going around any jacket."""
    face = np.r_[0, RADII[:-1], cuts(RADII[-1], RADIUS, m, 0.1, first=0.09)]
    tip = cuts(0, RADIUS, m, 0.20, first=0.20)[::-1]
    base = connect(at_z(face, GAP / 2), at_r(RADIUS, cuts(GAP / 2, START, m, m.local)))
    end = connect(at_r(RADIUS, cuts(STOP, TIP, m, 2 * m.local)), at_z(tip, TIP))
    inside = at_r(RADIUS, cuts(START, STOP, m, m.axial))
    if not coated:
        return connect(base, inside, end), None, None
    edge = cuts(RADIUS, OUTER, m, m.local)
    shared = connect(at_z(edge, START), at_r(OUTER, inside[:, 1]), at_z(edge[::-1], STOP))
    return connect(base, shared, end), len(base) - 1, connect(shared, inside[::-1])


def _matrix(ids, scale, n):
    selected = ids.ravel() >= 0
    values = np.broadcast_to(scale[:, None], ids.shape).ravel()
    return csr_matrix(
        (values[selected], (np.flatnonzero(selected), ids.ravel()[selected])), shape=(ids.size, n)
    )


@dataclass(frozen=True)
class Contour:
    """Map continuous quadratic electric and discontinuous linear magnetic fluxes."""

    resolution: Resolution
    start: np.ndarray
    length: np.ndarray
    tangent: np.ndarray
    collar: int  # split the two open contours here, or zero for one closed loop
    J: csr_matrix
    D: csr_matrix
    M: csr_matrix

    @property
    def count(self):
        return len(self.length)

    @property
    def size(self):
        return self.J.shape[1]

    @property
    def unknowns(self):
        return self.size - len(RADII)

    @property
    def metal_count(self):
        # The calculation without an interior always uses the actual bare outline.
        return self.unknowns

    def points(self, indices, t):
        return (
            self.start[indices, None]
            + (self.length[indices, None] * t)[..., None] * self.tangent[indices, None]
        )

    @classmethod
    def make(cls, resolution, path, electric, magnetic, free, *, air):
        start, finish = path[:-1], path[1:]
        if air:
            # Reverse the lower path. The axial electric current is even, the
            # radial component odd and the azimuthal magnetic flux even in z.
            start, finish = (
                np.vstack((start, finish[::-1] * [1, -1])),
                np.vstack((finish, start[::-1] * [1, -1])),
            )
            electric = np.vstack((electric, electric[::-1, [1, 0, 2]]))
            magnetic = np.vstack((magnetic, magnetic[::-1, ::-1]))
        length = np.linalg.norm(finish - start, axis=1)
        tangent = (finish - start) / length[:, None]
        n = free + len(RADII)
        J = _matrix(electric, length, n)
        M = _matrix(magnetic, length, n)
        # d q / d u on each panel, u running from 0 to 1.
        q = _matrix(electric, np.ones_like(length), free)
        derivative = np.array([[-1, 1, 4], [-1, 1, -4]])
        D = kron(eye(len(length)), derivative, format="csr") @ q
        # Source charge at the facing disks. Radius decreases on the lower disk.
        radial = np.column_stack((start[:, 0], finish[:, 0]))
        faces = (abs(start[:, 1]) == GAP / 2) & (tangent[:, 1] == 0)
        charge = np.zeros((len(length), 2, len(RADII)))
        for i, b in enumerate(RADII):
            on_disk = faces & (radial.max(1) <= b)
            charge[on_disk, :, i] = (
                -np.sign(start[on_disk, 1, None])
                * length[on_disk, None]
                * 2
                * radial[on_disk]
                / b**2
            )
        D = hstack((D, csr_matrix(charge.reshape(-1, len(RADII)))), format="csr")
        return cls(resolution, start, length, tangent, len(length) if air else 0, J, D, M)


def contours(m, coated=True):
    """Share the annular edges, outer cylinder and junction q across the two media."""
    path, first, loop = paths(m, coated)
    panels = len(path) - 1
    nodes = np.arange(panels + 1) - 1
    nodes[-1] = -1  # zero flux at either pole
    bubbles = panels - 1 + np.arange(panels)
    free = 2 * panels - 1
    q = np.column_stack((nodes[:-1], nodes[1:], bubbles))
    mphi = np.full((panels, 2), -1)
    material = None
    if coated:
        # Count the final -z panels of the loop. They follow metal in contact
        # with the jacket, carrying a distinct electric current and no M.
        contact = int(np.count_nonzero(np.diff(loop[:, 1]) < 0))
        shared = len(loop) - 1 - contact
        stop = first + shared
        mphi[first:stop] = free + np.arange(2 * shared).reshape(-1, 2)
        free += 2 * shared
        ends = np.r_[nodes[stop], free + np.arange(contact - 1), nodes[first]]
        extra = np.column_stack((ends[:-1], ends[1:], free + contact - 1 + np.arange(contact)))
        free += 2 * contact - 1
        iq = np.vstack((q[first:stop], extra))
        im = np.vstack((mphi[first:stop], np.full((contact, 2), -1)))
        material = Contour.make(m, loop, iq, im, free, air=False)
    return Contour.make(m, path, q, mphi, free, air=True), material
