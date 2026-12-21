"""Fixed-mesh reactions for the two faces of an open, voltage-driven PEC tube."""

from dataclasses import dataclass
from math import pi

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from scipy.special import roots_legendre

from experiments.physics.jacket.maxwell import (
    ETA,
    HALF,
    LENGTH,
    METAL,
    OUTER,
    WAVE,
    _axis,
    _combine,
    _graded,
)


K_PER_MHZ = 2 * pi / 299.8
MHZ_PER_RATIO = 299.8 / LENGTH
GAP = 0.002
FILM = METAL + 0.00005
RADII = np.array([METAL, FILM, np.sqrt(METAL * OUTER), OUTER])
HEIGHTS = np.r_[
    0.0, GAP / 2, 0.004, HALF * np.arange(1, 4) / 4, HALF - np.array([8, 4, 2, 1, 0]) * 0.001
]
MASKS = {
    "flush": (METAL, 0.0, HALF),
    "film": (FILM, 0.0, HALF),
    "feed1": (METAL, 0.001, HALF),
    "feed4": (METAL, 0.004, HALF),
    **{f"tips{tip}": (METAL, 0.0, HALF - tip * 0.001) for tip in (1, 2, 4, 8)},
}


def active(case):
    """Which boxes of the common annulus contain the jacket in this case."""
    lo, begin, end = MASKS[case]
    return (RADII[:-1, None] >= lo) & (HEIGHTS[None, :-1] >= begin) & (HEIGHTS[None, 1:] <= end)


def _grid(level):
    """Share every interface station through all changes of material and k."""
    degree, small, growth, per_wave, pml, space = {
        1: (3, 12e-6, 2.7, 10, 9, 1.0),
        2: (3, 3e-6, 2.25, 14, 13, 1.2),
    }[level]
    step = WAVE / per_wave
    start, width, depth = WAVE * space * np.array([0.45, 0.55, 1.2])

    def mesh(corners, splits):
        parts = [
            _graded(a, b, small, step, growth)[:-1]
            for a, b in zip(corners[:-1], corners[1:], strict=True)
        ]
        end = corners[-1]
        outside = [end]
        h = small
        while outside[-1] + h < end + start:
            outside.append(outside[-1] + h)
            h = min(growth * h, step)
        if end + start - outside[-1] < 0.3 * h:
            outside.pop()
        parts.extend([outside, np.linspace(end + start, end + start + width, pml + 1)])
        edges = np.unique(np.r_[np.concatenate(parts), splits])
        if np.diff(edges).min() < 0.05 * small:
            raise ValueError("unresolved partition")
        return edges, *_axis(edges, degree, end + start, width, depth)

    return (
        degree,
        mesh(np.array([0.0, METAL, FILM, OUTER]), RADII),
        mesh(HEIGHTS[[0, 1, 2, 6, 7, 8, 9, 10]], HEIGHTS),
    )


def _sample(edges, degree, cuts, radial):
    """Independent Gauss rule with each row scaled by the square root of its weight."""
    start, end = np.searchsorted(edges, [cuts[0], cuts[-1]])
    edges = edges[start : end + 1]
    h = np.diff(edges)
    order = degree + 7
    t, w = roots_legendre(order)
    xi = np.linspace(-1.0, 1.0, degree + 1)
    x = edges[:-1, None] + h[:, None] * (t + 1) / 2
    weight = np.sqrt((w / 2) * h[:, None] / (x if radial else 1.0))
    basis = []
    for k in range(len(xi)):
        poly = np.polynomial.Polynomial.fromroots(np.delete(xi, k))
        basis.append(poly / poly(xi[k]))
    ids = (np.arange(len(h))[:, None] * degree + np.arange(degree + 1)).repeat(order, axis=0)
    rows = np.arange(len(ids) + 1) * (degree + 1)

    def matrix(values):
        return sparse.csr_matrix(
            (values.ravel(), ids.ravel(), rows), shape=(len(ids), len(h) * degree + 1)
        )

    values = np.stack([p(t) for p in basis], axis=-1)
    slopes = np.stack([p.deriv()(t) for p in basis], axis=-1)
    return (
        matrix(weight[:, :, None] * values),
        matrix((weight * 2 / h[:, None])[:, :, None] * slopes),
        np.searchsorted(edges, cuts[:-1]) * order,
    )


@dataclass
class Field:
    case: str
    eps: float
    mhz: float
    q: np.ndarray
    y: complex
    dy: complex
    residual: float

    @property
    def k(self):
        return self.mhz * K_PER_MHZ

    @property
    def drive(self):
        return 2j * pi * self.k / ETA


class Model:
    """Peak 1 V. q=2πr Hφ, admittance in S and dy in S/MHz."""

    def __init__(self, level):
        p, (re, r, radial), (ze, z, axial) = _grid(level)
        cut, tip = np.searchsorted(r, METAL), np.searchsorted(z, HALF)
        nr, nz = len(r), len(z)
        idx = np.arange(nr * nz).reshape(nr, nz)
        outside = idx.copy()
        outside[cut, :tip] = nr * nz + np.arange(tip)
        size = nr * nz + tip

        def scatter(matrix, indices):
            matrix.eliminate_zeros()
            data = matrix.tocoo()
            ids = indices.ravel()
            coo = sparse.coo_matrix((data.data, (ids[data.row], ids[data.col])), shape=(size, size))
            return coo.tocsr()[nz:, nz:]

        kz, mz = axial(np.ones(len(ze) - 1))
        self.base, self.mass = 0, 0
        inside = re[1:] <= METAL
        for mask, indices in ((inside, idx), (~inside, outside)):
            kr, mr = radial(mask, radial=True)
            self.base += scatter(_combine(kr, mr, kz, mz), indices)
            self.mass += scatter(sparse.kron(mr, mz, format="csr"), indices)

        def material(case):
            low, begin, end = MASKS[case]
            kr, mr = radial((re[:-1] >= low) & (re[1:] <= OUTER), radial=True)
            kz, mz = axial((ze[:-1] >= begin) & (ze[1:] <= end))
            return scatter(_combine(kr, mr, kz, mz), outside)

        self._material = material
        self._cache = {}
        port = np.zeros(size)
        v = axial(ze[1:] <= GAP / 2)[1].sum(axis=1).A1.real / GAP
        port[outside[cut]] += v
        port[idx[cut]] -= v
        self.port = port[nz:]
        self.samples = outside[cut : np.searchsorted(r, OUTER) + 1, : tip + 1] - nz
        self.r = _sample(re, p, RADII, True)
        self.z = _sample(ze, p, HEIGHTS, False)

    def material(self, case):
        if case not in self._cache:
            self._cache[case] = self._material(case)
        return self._cache[case]

    def solve(self, case, eps, mhz, *, perturb=None):
        k = mhz * K_PER_MHZ
        drive = 2j * pi * k / ETA
        A = self.base + (1 / eps - 1) * self.material(case) - k**2 * self.mass
        if perturb:
            # Additional local material change for the centred difference.
            keep, step = perturb
            A += (1 / (eps + step) - 1 / eps) * (self.material(case) - self.material(keep))
        rhs = drive * self.port
        q = spsolve(A.tocsc(), rhs, permc_spec="MMD_AT_PLUS_A")
        y = 2 * self.port @ q
        dy = (y + 4 * k**2 / drive * (q @ (self.mass @ q))) / mhz
        residual = np.linalg.norm(A @ q - rhs) / np.linalg.norm(rhs)
        return Field(case, eps, mhz, q, y, dy, residual)

    def gradients(self, field):
        """Components in electric-field order, Er ∝ -Q_z, Ez ∝ Q_r."""
        q = field.q[self.samples]
        vr, dr, _ = self.r
        vz, dz, _ = self.z
        return np.array([-(dz @ (vr @ q).T).T, (vz @ (dr @ q).T).T])

    def product(self, left, right):
        """Unconjugated stiffness by component, radial band and axial band."""
        v = np.add.reduceat(left * right, self.r[2], axis=1)
        return np.add.reduceat(v, self.z[2], axis=2)

    def local(self, field):
        """Derivative with respect to permittivity in each jacket box."""
        u = self.gradients(field)
        return 2 / (field.drive * field.eps**2) * self.product(u, u) * active(field.case)
