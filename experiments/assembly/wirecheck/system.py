"""Archived smooth doublet and an independently tested spectral support."""

from dataclasses import dataclass
from functools import cached_property
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy import linalg

from experiments.bends import fields, geometry, surface
from experiments.physics.doublet import reduced

from . import mast, reactions
from .cylinders import N, P, Q
from .mast import K
from .tables import ETA, columns


def cached(directory, name, parameters, modules, make):
    """Reuse an identical numerical block only for the same inputs and source files."""
    if directory is None:
        return make()
    files = [Path(mod.__file__) for mod in modules]
    files += [Path(surface.__file__).with_name("integrals.cpp")]
    digest = sha256(repr(parameters).encode())
    for path in files:
        digest.update(path.read_bytes())
    path = Path(directory) / f"{name}-{digest.hexdigest()[:24]}.npy"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        temp = path.with_suffix(".partial")
        with temp.open("wb") as f:
            np.save(f, make(), allow_pickle=False)
        temp.replace(path)
    return np.load(path, mmap_mode="r", allow_pickle=False)


@dataclass(frozen=True)
class Doublet:
    level: int = 2
    exchange: int = 0
    angular: int = 2
    order: int = 10

    @cached_property
    def tube(self):
        return geometry.doublet(level=self.level, exchange=self.exchange)

    def matrix(self, directory=None):
        def assemble():
            return reduced.Equation(self.tube, self.angular, self.order).a

        return cached(directory, "wire", self, (geometry, reduced, surface), assemble)

    def interaction(self, rod, h, rule, directory=None):
        def assemble():
            return np.stack(reactions.mutual(self.tube, self.angular, rod, h, rule=rule))

        return cached(
            directory,
            "coupling",
            (self.level, self.exchange, self.angular, rod, h, rule),
            (geometry, fields, surface, reactions, mast),
            assemble,
        )

    def select(self, angular):
        if not 1 <= angular <= self.angular:
            raise ValueError("need free sine, cosine and mean currents")
        count = 2 * self.tube.n - 1
        n = 2 * self.angular + 1
        groups = np.arange(count * n).reshape(count, n)
        return np.r_[groups[:, : 2 * angular + 1].ravel(), count * n + np.arange(self.tube.n)]


class Factor:
    """Symmetric equilibration, with a single factorization across right-hand sides."""

    def __init__(self, matrix):
        self.scale = 1 / np.sqrt(np.max(abs(matrix), axis=1))
        a = matrix * self.scale
        a *= self.scale[:, None]
        self.factor = linalg.lu_factor(a.T, overwrite_a=True)

    def solve(self, rhs):
        scale = self.scale if rhs.ndim == 1 else self.scale[:, None]
        return scale * linalg.lu_solve(self.factor, scale * rhs, trans=1)


class Feed:
    def __init__(self, doublet, matrix, angular=None):
        self.tube = doublet.tube
        self.m = doublet.angular if angular is None else angular
        self.cols = doublet.select(self.m)
        self.a = matrix if self.m == doublet.angular else matrix[np.ix_(self.cols, self.cols)]
        self.admittance = Factor(self.a)
        self.v, _ = surface._maps(self.tube, self.m, True)
        width = 2 * self.m + 1
        stride = 3 * width + 1
        test = (
            0.5 * (self.v[::stride] + self.v[width::stride]) + (2 / 3) * self.v[3 * width :: stride]
        )
        self.b = test.T @ (self.tube.drive * self.tube.length)
        self.j0 = self.admittance.solve(self.b)
        self.z0 = 1 / (self.b @ self.j0)
        self._bare = {}

    def currents(self, j):
        width = 2 * self.m + 1
        cols = (self.v @ j).reshape(self.tube.n, -1)
        return reduced.Current(
            self.tube,
            cols[:, : 2 * width].reshape(self.tube.n, 2, width),
            cols[:, 2 * width : 3 * width] / self.tube.a,
            cols[:, -1],
            1 / (self.b @ j),
            len(j),
            np.nan,
            j,
        )

    def bare(self, *, high=True):
        if high not in self._bare:
            residual = np.linalg.norm(self.a @ self.j0 - self.b) / np.linalg.norm(self.b)
            self._bare[high] = measure(self.currents(self.j0), residual, high=high)
        return self._bare[high]

    def loaded(self, rod, block, cross, gap, *, high=True):
        """Eliminate the wire currents. Keep all mutual feedback in the solve."""
        x, dx = cross
        response = self.admittance.solve(x.T)
        coeff = Factor(block - x @ response).solve(-(x @ self.j0))
        j = self.j0 - response @ coeff
        norm = np.linalg.norm
        residual = np.hypot(
            norm(self.a @ j + x.T @ coeff - self.b), norm(block @ coeff + x @ j)
        ) / norm(self.b)
        port = self.currents(j)
        z = port.z
        delta = z - self.z0
        # Ordinary transpose for reaction. The physical norm R below instead
        # uses the derivative of the squared complex magnitude.
        reaction = z * self.z0 * (coeff @ (x @ self.j0))
        slope = 2 * z**2 * (coeff @ (dx @ j))
        dr = (slope * delta.conjugate()).real / (abs(self.z0) * abs(delta))
        return dict(
            **measure(
                port, residual, extra=rod.elements(coeff, gap, extra=16 if high else 10), high=high
            ),
            **columns(Z0=self.z0, delta=delta, slope=slope),
            reaction_error=abs(delta - reaction),
            R=abs(delta / self.z0),
            dR=dr,
        )


def ring(sol, side, z=8.0):
    """Exact ring integral in physical +z, including the panel bubble."""
    tube = sol.tube
    u = (z - tube.origin[:, 2]) * side / tube.length
    panel = np.flatnonzero(
        (tube.tangent[:, 2] == side)
        & (side * tube.origin[:, 1] > 0)
        & (u >= 0)
        & (u <= 1)
        & ~tube.curvature.any(axis=1)
    )[0]
    a = u[panel]
    b, c = sol.axial[panel, :, 0]
    return side * ((1 - a) * b + a * c + 4 * a * (1 - a) * sol.bubble[panel])


def measure(port, residual, *, extra=None, high=True):
    if not residual < 1e-8:
        raise ArithmeticError(f"full equation residual {residual:.3e}")
    pos, j = fields.elements(port, order=8 if high else 6, around=12 if high else 9)
    if extra is not None:
        pos = np.vstack((pos, extra[0]))
        j = np.vstack((j, extra[1]))
    theta, phi, w = fields.sphere(12 if high else 10)
    far = fields.field(K, (pos, j), theta, phi)
    work = 0.5 * (1 / port.z).real
    rad = fields.norm2(far, w) / (2 * ETA)
    moment = np.exp(1j * K * (pos @ N)) @ j
    field = (-1j * ETA * K / (4 * np.pi * np.sqrt(work))) * moment
    a, b = ring(port, 1), ring(port, -1)
    return dict(
        residual=residual,
        **columns(
            Z=port.z, Iplus=a, Iminus=b, C=(a + b) / 2, D=(a - b) / 2, Fp=P @ field, Fq=Q @ field
        ),
        accepted_w=work,
        radiated_w=rad,
    )
