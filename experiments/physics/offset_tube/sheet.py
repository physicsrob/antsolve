"""Open sheet in all four reflection sectors. Radiation and mutual testing use real space."""

from functools import cached_property
from itertools import product

import numpy as np
from scipy import sparse, special

from ..clearance.plate import FACTOR, K, L, Axis, Plate, contour
from ..clearance.radiation import samples


def knots(n):
    """Positive half of the rim-graded sheet knots, in units of L."""
    if n < 2 or n % 2:
        raise ValueError("use positive even cell counts")
    return np.sin(np.pi / 2 * np.linspace(0, 1, n // 2 + 1))


class Sector(Plate):
    """One pair of reflection signs for the y and z rooftop hats."""

    @property
    def split(self):
        return self.y.n * self.z.derivative.shape[1]

    def matrix(self, order):
        # The two hat counts vary with parity. Keep the pulse counts fixed.
        delta = min(np.diff(a.positive).min() for a in (self.y, self.z))
        t, w = contour(order, 6 / delta, tail=True)
        y, z = [list(zip(*(axis.gram(q) for q in t))) for axis in (self.y, self.z)]

        def gram(i, j):
            u, v = np.asarray(y[i]), np.asarray(z[j])
            a, b = u.shape[1], v.shape[1]
            raw = u.reshape(len(t), -1).T @ (w[:, None] * v.reshape(len(t), -1))
            return raw.reshape(a, a, b, b).transpose(0, 2, 1, 3).reshape(a * b, a * b)

        d = self.divergence
        block = -d.T @ gram(0, 0) @ d
        n = self.split
        block[:n, :n] += K**2 * gram(0, 1)
        block[n:, n:] += K**2 * gram(1, 0)
        return FACTOR * (block + block.T) / 2

    def moment(self, ray, current):
        def fourier(axis, coord):
            u, p, h = samples(axis, 6)
            phase = np.exp(1j * K * np.outer(coord, u))
            return phase @ p, phase @ h

        py, hy = fourier(self.y, ray[:, 1])
        pz, hz = fourier(self.z, ray[:, 2])
        jz = current[: self.split].reshape(self.y.n, -1)
        jy = current[self.split :].reshape(-1, self.z.n)
        zero = np.zeros(len(ray))
        return np.column_stack((zero, ((hy @ jy) * pz).sum(1), ((py @ jz) * hz).sum(1)))

    @cached_property
    def projection(self):
        """Flux on full grid from coefficients of one parity sector."""

        def lift(axis):
            n, sign = axis.n, -1 if axis.odd_hat else 1
            pulses = np.vstack((-sign * np.eye(n)[::-1], np.eye(n)))
            hats = np.vstack((sign * np.eye(n)[:0:-1], np.eye(n)))[:, int(axis.odd_hat) :]
            return sparse.csr_matrix(pulses), sparse.csr_matrix(hats)

        py, hy = lift(self.y)
        pz, hz = lift(self.z)
        return sparse.block_diag((sparse.kron(py, hz), sparse.kron(hy, pz)), format="csr")


def sections(y, z):
    return [Sector(Axis(y, a), Axis(z, b)) for a, b in product((True, False), repeat=2)]


def potentials(points, gap, y, z, order):
    """Integrals of G on every full-grid current and divergence, before tube testing."""
    u, w = special.roots_legendre(order)
    u, w = (1 + u) / 2, w / 2

    def rule(knots):
        h = np.r_[-knots[:0:-1], knots]
        delta = np.diff(h)
        return (h[:-1, None] + delta[:, None] * u).ravel(), delta

    sy, dy = rule(y)
    sz, dz = rule(z)
    ny, nz = len(dy), len(dz)
    nodes = points.reshape(-1, 3)
    # The scalar basis is a unit-integral pulse product. Its first moments
    # provide the linear shape functions to either side of each interior hat.
    weights = np.stack((np.outer(w, w), np.outer(u * w, w), np.outer(w, u * w)))
    data = np.empty((3, len(nodes), ny, nz), complex)
    batch = max(1, 512_000 // (len(sy) * len(sz)))
    for first in range(0, len(nodes), batch):
        part = slice(first, first + batch)
        x, a, b = nodes[part, :, None].transpose(1, 0, 2)
        r = np.sqrt((((x + gap / L) ** 2 + (a - sy) ** 2)[:, :, None]) + ((b - sz) ** 2)[:, None])
        g = (np.cos(K * r) - 1j * np.sin(K * r)) / r
        data[:, part] = np.einsum("nijuv,kjv->kniu", g.reshape(-1, ny, order, nz, order), weights)
    pulse, fy, fz = data * FACTOR
    zhat = fz[:, :, :-1] * dz[:-1] + (pulse - fz)[:, :, 1:] * dz[1:]
    yhat = fy[:, :-1] * dy[None, :-1, None] + (pulse - fy)[:, 1:] * dy[None, 1:, None]
    # Negate the source divergence as prescribed by the weak EFIE.
    charge = (np.diff(pulse, axis=2), np.diff(pulse, axis=1))
    return tuple(a.reshape(*points.shape[:2], -1) for a in (zhat, yhat, *charge))


def prolongation(fine_y, fine_z, coarse_y, coarse_z):
    """Map coarser rooftops exactly into a refinement for shared mutual quadrature."""

    def lift(fine, coarse):
        if not np.isin(coarse, fine).all():
            raise ValueError("grids must be nested")
        x, y = (np.r_[-t[:0:-1], t] for t in (fine, coarse))
        index = y.searchsorted((x[1:] + x[:-1]) / 2) - 1
        p = np.eye(len(y) - 1)[index] * (np.diff(x) / np.diff(y)[index])[:, None]
        h = np.column_stack([np.interp(x[1:-1], y, e) for e in np.eye(len(y))[1:-1]])
        return sparse.csr_matrix(p), sparse.csr_matrix(h)

    py, hy = lift(fine_y, coarse_y)
    pz, hz = lift(fine_z, coarse_z)
    return sparse.block_diag((sparse.kron(py, hz), sparse.kron(hy, pz)), format="csr")
