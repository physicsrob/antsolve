"""Cylindrical m=0 Yee model of a flat PEC pin at a coaxial aperture.

The only unknown per vacuum cell is Q = 2 pi r H_phi. Distances in mm,
frequency in GHz, exp(+i omega t). Metal surfaces are exact grid lines.
"""

from dataclasses import dataclass
from math import pi
from typing import NamedTuple

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import spsolve

A, B, H = 1.17, 2.20, 31.25
C = 299.8


def divide(edges, factor):
    start = np.array(edges[:-1])
    return np.r_[
        (start[:, None] + np.diff(edges)[:, None] * np.arange(factor) / factor).ravel(),
        edges[-1],
    ]


def stretch(edges, end):
    """Match in the real domain, stretch smoothly to 150 mm imaginary distance."""
    return edges - 150j * np.maximum((edges - end) / 50, 0) ** 3


def radial_mesh(pin, wall, factor, end):
    # Use 12 and 10 cells inside the pin and across the coax aperture.
    inner = np.linspace(0, pin, 13)
    slot = np.linspace(pin, wall, 11)
    start = np.linspace(wall, wall + 0.40, 5)
    ramp = [start[-1]]
    step = 0.1
    while step * 1.4 < H / 10:
        step *= 1.4
        ramp.append(ramp[-1] + step)
    n = int(np.ceil((end - ramp[-1]) / (H / 10)))
    air = np.linspace(ramp[-1], end, n + 1)
    layer = np.linspace(end, end + 50, 17)
    edges = np.r_[inner[:-1], slot[:-1], start[:-1], ramp[:-1], air[:-1], layer]
    return stretch(divide(edges, factor), end)


def axial_mesh(cells, end, region):
    """Hold all coarse grid lines fixed and subdivide selected intervals."""
    coarse = np.linspace(0, end + 50, round((end + 50) / (H / 10)) + 1)
    if cells % 10 or cells < 10:
        raise ValueError("choose a positive multiple of ten cells")
    groups = {
        "all": range(len(coarse) - 1),
        "feed": range(2),
        "middle": range(4, 8),
        "tip": range(8, 12),
        "both": (*range(2), *range(8, 12)),
    }
    pieces = [
        np.linspace(left, right, cells // 10 if j in groups[region] else 1, endpoint=False)
        for j, (left, right) in enumerate(zip(coarse, coarse[1:]))
    ]
    return stretch(np.r_[np.concatenate(pieces), coarse[-1]], end)


def outgoing(cosine):
    """Outgoing sample ratio below a uniform discrete line, including cutoff."""
    c = np.asarray(cosine)
    return np.where(
        c > 1,
        1 / (np.maximum(c, 1) + np.sqrt(np.maximum(c * c - 1, 0))),
        c - 1j * np.sqrt(np.maximum(1 - c * c, 0)),
    )


class Line:
    """Eliminate a semi-infinite discrete coax below the aperture."""

    def __init__(self, faces, dz):
        dr = np.diff(faces)
        center = (faces[1:] + faces[:-1]) / 2
        self.weights = dr / center
        self.dz = dz
        D = np.diff(np.eye(len(center)), axis=0)
        matrix = D.T @ (D / (faces[1:-1] * np.diff(center))[:, None])
        self.mu2, self.vectors = eigh(matrix, np.diag(self.weights))
        # Keep the analytic zero eigenvalue of the constant TEM current.
        self.mu2[0] = 0
        self.basis = self.weights[:, None] * self.vectors

    def terms(self, k):
        c = 1 + 0.5 * self.dz**2 * (self.mu2 - k**2)
        if c[0] <= -1 or c[1] <= 1:
            raise ValueError("requires one propagating mode below the grid cutoff")
        ratios = outgoing(c)
        frame = np.sqrt(ratios[0])
        diagonal = (1 - ratios) / self.dz
        matrix = (self.basis * diagonal) @ self.basis.T
        rhs = self.weights * (1 / frame - frame**3) / self.dz
        return matrix, rhs, frame

    def reflection(self, q, frame):
        # Reflected current and reflected voltage have opposite signs.
        return frame * (frame - self.weights @ q / self.weights.sum())


class Observation(NamedTuple):
    gamma: complex
    flux: float


@dataclass(frozen=True)
class Grid:
    cells: int = 10
    radial: int = 1
    end: float = 93.75
    region: str = "all"
    pin: float = A
    wall: float = B


class Model:
    def __init__(self, mesh):
        r = radial_mesh(mesh.pin, mesh.wall, mesh.radial, mesh.end)
        z = axial_mesh(mesh.cells, mesh.end, mesh.region)
        rc, zc = (r[1:] + r[:-1]) / 2, (z[1:] + z[:-1]) / 2
        dr, dz = np.diff(r), np.diff(z)
        # Mask the solid pin. Missing neighbours have zero normal derivative.
        vacuum = (rc.real[None, :] > mesh.pin) | (zc.real[:, None] > H)
        idx = np.full(vacuum.shape, -1, dtype=int)
        self.size = int(vacuum.sum())
        idx[vacuum] = np.arange(self.size)
        mark = (rc.real > mesh.pin) & (rc.real < mesh.wall)
        self.port = idx[0, mark]
        self.line = Line(r.real[(r.real >= mesh.pin) & (r.real <= mesh.wall)], dz[0].real)

        # Sum fluxes on each face once. Keep a closed surface one cell
        # inside the stretch for an independent real power measurement.
        ir = int(np.searchsorted(r.real, mesh.end)) - 1
        iz = int(np.searchsorted(z.real, mesh.end)) - 1
        inside = np.zeros_like(vacuum)
        inside[:iz, :ir] = True
        fluxes, stencils = [], []
        for axis, weights in (
            (1, dz[:, None] / (r[1:-1] * np.diff(rc))[None, :]),
            (0, (dr / rc)[None, :] / np.diff(zc)[:, None]),
        ):
            pre = (slice(None), slice(None, -1)) if axis else (slice(None, -1), slice(None))
            post = (slice(None), slice(1, None)) if axis else (slice(1, None), slice(None))
            mask = vacuum[pre] & vacuum[post]
            across = mask & inside[pre] & ~inside[post]
            fluxes.append((idx[pre][across], idx[post][across], weights[across].real))
            i, j, v = idx[pre][mask], idx[post][mask], weights[mask]
            stencils.append((np.r_[i, i, j, j], np.r_[i, j, i, j], np.r_[v, -v, -v, v]))
        self.fluxes = fluxes
        rows, cols, data = (np.concatenate(a) for a in zip(*stencils))
        self.shape = (self.size, self.size)
        self.mass = (dz[:, None] * (dr / rc)[None, :])[vacuum]
        regular = vacuum[:, 0]
        # A regular Q goes as r^2, so (1/r) dQ/dr = 2 Q(r0) / r0^2 at the axis.
        axial = np.zeros(self.size, dtype=complex)
        axial[idx[regular, 0]] = 2 * dz[regular] / rc[0] ** 2
        self.operator = coo_matrix((data, (rows, cols)), shape=self.shape).tocsc() + diags(axial)

    def observe(self, ghz):
        k = 2 * pi * ghz / C
        block, feed, frame = self.line.terms(k)
        port = self.port
        rows, cols = np.meshgrid(port, port, indexing="ij")
        mouth = coo_matrix((block.ravel(), (rows.ravel(), cols.ravel())), shape=self.shape)
        rhs = np.zeros(self.size, dtype=complex)
        rhs[port] = feed
        eq = self.operator - diags(k * k * self.mass) + mouth
        q = spsolve(eq, rhs, permc_spec="MMD_AT_PLUS_A")
        gamma = self.line.reflection(q[port], frame)
        flux = -sum((q[i].conj() * q[j]).imag @ weights for i, j, weights in self.fluxes)
        incident = -self.line.weights.sum() * (frame**2).imag / self.line.dz
        return Observation(gamma, flux / incident)
