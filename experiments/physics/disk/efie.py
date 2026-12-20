"""Scaled electric sheet equation on rotating sectors under normal incidence."""

from ctypes import CDLL, c_int, c_double
from dataclasses import dataclass
from functools import lru_cache
from math import factorial, pi
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import torch

from ...bends import fields, rwg
from ...bends.facets import Mesh
from .mesh import modes

ETA = rwg.ETA
DEGREE = 18


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "moments.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                f"-DDISK_DEGREE={DEGREE}",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("moments.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        f = CDLL(str(lib)).moments
    buf = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [c_int, buf, buf, c_int, buf, c_int, buf, c_double, buf]
    f.restype = None
    return f


def block(test, source, near, far, cutoff):
    """Unprojected, unsymmetrized real moments on one pair of equal-sized sectors."""
    n = len(test)
    if not (
        test.shape == source.shape == (n, 3, 2)
        and near.shape == (len(near), 4)
        and far.shape == (len(far), 4)
    ):
        raise ValueError("invalid triangle or barycentric rule shape")
    out = np.zeros((DEGREE + 3, 3 * n, 3 * n))
    _kernel()(n, test, source, len(near), near, len(far), far, cutoff, out)
    return out


def _quarter(a):
    """Right-multiply by the quarter-turn on cosine and sine columns."""
    first, last = np.split(a, 2, axis=-1)
    return np.concatenate((-last, first), axis=-1)


def projected(mesh, sides, *, order=12, cutoff=1.5, smooth=6):
    """Direct P^T M P without constructing M for the full polygon."""
    p = modes(mesh, sides)
    t = np.ascontiguousarray(mesh.points[mesh.triangles, :2].reshape(sides, -1, 3, 2))
    near, far = rwg._rule(order), rwg._smooth(smooth)
    row = np.zeros((DEGREE + 3, *p.shape[1:]))
    for q, inc in zip(t, p, strict=True):
        row += block(t[0], q, near, far, cutoff) @ inc
    # P_s = P_0 R_s. Sum R_s^T (P_0^T row) R_s by averaging
    # cos^2 and sin^2 to 1/2, cos sin to 0. No transpose copying.
    u = p[0].T @ row
    moments = (u + _quarter(_quarter(u).transpose(0, 2, 1)).transpose(0, 2, 1)) * (sides / 2)
    drive = (t[..., 0].mean(axis=2, keepdims=True) - t[..., 0]) / 2
    p = p.reshape(-1, p.shape[-1])
    return moments, p.T @ drive.ravel(), p


def _directions():
    # Even about the plane of the sheet. Only azimuths 0 and pi/2
    # are needed for the two excited angular harmonics of a disk.
    mu, w = np.polynomial.legendre.leggauss(12)
    mu = np.repeat(mu[6:], 2)
    axes = np.tile(np.eye(2), (6, 1))
    ray = np.sqrt(1 - mu[:, None] ** 2) * axes
    return ray, np.repeat(w[6:] * 2 * pi, 2)


@dataclass
class System:
    mesh: Mesh
    moments: torch.Tensor
    drive: torch.Tensor
    projection: torch.Tensor
    phase: torch.Tensor
    basis: torch.Tensor
    ray: torch.Tensor
    weights: torch.Tensor

    @classmethod
    def build(cls, mesh, sides, **kwargs):
        moments, drive, projection = projected(mesh, sides, **kwargs)
        # Powers of x are dimensionless, all remaining dimensions refer
        # to a = 1. The unknowns are edge flux divided by radius.
        constants = [(-1j) ** n / factorial(n) for n in range(len(moments))]
        coeff = moments * np.array(constants)[:, None, None]
        t = mesh.points[mesh.triangles, :2]
        quad = rwg._smooth(6)
        r = quad[:, :3] @ t
        basis = (r[:, :, None] - t[:, None]) * (quad[None, :, 3, None, None] / 2)
        ray, w = _directions()
        phase = ray @ r.reshape(-1, 2).T
        return cls(
            mesh,
            *map(
                torch.from_numpy,
                (
                    coeff,
                    drive.astype(complex),
                    projection.astype(complex),
                    phase,
                    basis.astype(complex),
                    ray.astype(complex),
                    w,
                ),
            ),
        )

    def matrix(self, x):
        # Horner form also gives an ordinary partial derivative at x > 0.
        z = self.moments[-1]
        for c in reversed(self.moments[:-1]):
            z = x * z + c
        return z * (1j * ETA / (4 * pi * x))

    def current(self, x):
        return torch.linalg.solve(self.matrix(x), self.drive)

    def outgoing(self, current):
        return (self.projection @ current).reshape(-1, 3)

    def observe(self, x, current):
        """Q from integrated radiation, Qext from work on the prescribed wave."""
        j = (self.basis * self.outgoing(current)[:, None, :, None]).sum(2)
        f = torch.exp(1j * x * self.phase) @ j.reshape(-1, 2)
        transverse = (abs(f) ** 2).sum(-1) - abs((f * self.ray).sum(-1)) ** 2
        qscat = (ETA * x / (4 * pi)) ** 2 * (self.weights @ transverse) / pi
        qext = ETA * (self.drive @ current).real / pi
        return qscat, qext

    def evaluate(self, x):
        a = torch.tensor(x, dtype=torch.float64, requires_grad=True)
        current = self.current(a)
        scatter, extinction = self.observe(a, current)
        (slope,) = torch.autograd.grad(scatter, a)
        return scatter.item(), slope.item(), extinction.item()

    def full_sphere(self, x, current, order=10):
        """Independent ordinary radiation calculation with all angles."""
        elements = rwg.elements(self.mesh, self.outgoing(current).detach().numpy())
        theta, phi, w = fields.sphere(order)
        far = fields.field(x, elements, theta, phi)
        return fields.norm2(far, w) / pi, far
