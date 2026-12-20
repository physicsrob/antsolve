"""Independent smooth cylinder and rooftop plate, coupled to volume field averages.

The conductor solve uses global axial and azimuthal functions on the tube
and all four parity sectors of an open rectangular sheet. External fields
are integrated in real space using the electric dyadic in SI units.
"""

from types import SimpleNamespace

import numpy as np
from scipy import linalg, sparse
from numpy.polynomial.legendre import leggauss

from ...physics.offset_tube import model, sheet, tube
from ...physics.offset_tube.tube import ETA, K, L
from .system import Metal

AXIS = np.array([0.0, 0.0, 1.0])
ORIGIN = np.zeros(3)
GAP = 0.15
WAVENUMBER = K / L


def dyad(points, sources):
    """E per unit electric current moment, outside all source points, in V/m per A m."""
    dr = (points[:, None, :] - sources[None, :, :]).transpose(2, 0, 1)
    r2 = np.einsum("ibj,ibj->bj", dr, dr)
    r = np.sqrt(r2)
    q = WAVENUMBER * r
    g = (ETA / (4j * np.pi * WAVENUMBER)) * np.exp(-1j * q) / (r2 * r)
    a = g * (q**2 - 1 - 1j * q)
    b = g * (3 + 3j * q - q**2) / r2

    def component(i, j):
        value = b * (dr[i] * dr[j])
        return value + a if i == j else value

    return component


def tube_samples(n, m, points, axial, around):
    """Apply the exact modal current shapes to separately sampled electric dyadics."""
    nodes, tangent, theta, phi = tube.grid(axial, around, AXIS, ORIGIN)
    sources = L * nodes.reshape(-1, 3)
    u, b = tube.axial_basis(n, theta)
    f, h = (np.stack(a) for a in zip(*tube.azimuthal_basis(m, phi)))
    out = np.empty((len(points), 3, 2 * m + 1, 2 * n + 1), complex)
    for start in range(0, len(points), 32):
        sl = slice(start, start + 32)
        green = dyad(points[sl], sources)
        for i in range(3):
            z = green(i, 2).reshape(-1, axial, around)
            phi_current = sum(
                green(i, j).reshape(-1, axial, around) * tangent[:, j] for j in (0, 1)
            )
            out[sl, i, :, :n] = (z @ f.T).swapaxes(1, 2) @ u.T
            out[sl, i, :, n:] = (phi_current @ h.T).swapaxes(1, 2) @ b.T
    # Tube functions include axial quadrature in half-length units and mean over phi.
    return out.reshape(len(points) * 3, -1) * (L / around)


def axis_quadrature(knots, order):
    """Integrate unit-area pulses and unit-peak interior rooftop functions."""
    grid = np.r_[-knots[:0:-1], knots]
    delta = np.diff(grid)
    u, w = leggauss(order)
    u, w = (u + 1) / 2, w / 2
    x = (grid[:-1, None] + delta[:, None] * u).ravel()
    pulse = sparse.kron(sparse.eye(len(delta)), w[:, None], format="csr")
    rise = sparse.kron(sparse.diags(delta), (u * w)[:, None], format="csr")
    fall = sparse.kron(sparse.diags(delta), ((1 - u) * w)[:, None], format="csr")
    return x, pulse, rise[:, :-1] + fall[:, 1:]


def sheet_samples(knots, points, order):
    """Operator for unrestricted full-grid z and y currents before parity projection."""
    x, pulse, hat = axis_quadrature(knots, order)
    y, z = np.meshgrid(L * x, L * x, indexing="ij")
    sources = np.column_stack((np.full(y.size, -GAP), y.ravel(), z.ravel()))
    zhat = sparse.kron(pulse, hat, format="csr") * L
    yhat = sparse.kron(hat, pulse, format="csr") * L
    split = zhat.shape[1]
    out = np.empty((len(points), 3, 2 * split), complex)
    chunk = max(1, 200000 // len(sources))
    for start in range(0, len(points), chunk):
        sl = slice(start, start + chunk)
        green = dyad(points[sl], sources)
        for i in range(3):
            out[sl, i, :split] = green(i, 2) @ zhat
            out[sl, i, split:] = green(i, 1) @ yhat
    return out.reshape(len(points) * 3, -1)


class Circular(Metal):
    """One continuous driven tube with unrestricted azimuth, next to a detached plate."""

    def __init__(self, n, m, plate):
        self.n, self.m = n, m
        self.knots = sheet.knots(plate)
        self.sectors = sheet.sections(self.knots, self.knots)
        self.projection = sparse.hstack([s.projection for s in self.sectors], format="csr")
        wire, v = tube.equation(n, m)
        self.nwire = len(v)
        matrices = [s.matrix(12) for s in self.sectors]
        self.splits = np.cumsum([len(a) for a in matrices[:-1]])
        z = linalg.block_diag(wire, *matrices)
        drive = np.pad(v, (0, len(z) - len(v)))
        c = model.mutual(
            n,
            m,
            self.knots,
            self.knots,
            GAP,
            axial=n + 32,
            around=2 * m + 8,
            order=5,
            axis=AXIS,
            center=ORIGIN,
        )
        projected = c @ self.projection
        z[: len(v), len(v) :] = projected
        z[len(v) :, : len(v)] = projected.T
        super().__init__(SimpleNamespace(Z=z, v=drive, k=WAVENUMBER))

    def samples(self, points, order):
        # Extra axial and angular nodes resolve the closest point on the moving grid.
        wire = tube_samples(self.n, self.m, points, self.n + 10 * order, 2 * self.m + order)
        sheet_op = sheet_samples(self.knots, points, order) @ self.projection
        return np.hstack((wire, sheet_op))

    def far(self, current, directions):
        tube_current = current[: self.nwire]
        sector_currents = np.split(current[self.nwire :], self.splits)
        solution = model.Solution(
            0.0,
            self.n,
            self.m,
            tube_current,
            list(zip(self.sectors, sector_currents, strict=True)),
            GAP,
            AXIS,
            ORIGIN,
        )
        return solution.field(directions)
