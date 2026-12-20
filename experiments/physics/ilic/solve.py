"""Solve the coupled wire-dielectric system by eliminating the wire."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from .gaussian import Grid
from .wire import antenna, point_matrix, tube


def mesh(level, *, linear=True, gap=0.01):
    """Keep the mesh spacing fixed when testing alternative interpretations of the gap."""
    grading = 0.01
    u = np.linspace(0, 1, level + 1)

    def transverse(length):
        end = length * 1.25
        t = np.exp(u * np.log((1 + length / grading) / (1 - length / end)))
        return (t - 1) / (1 / grading + t / end)

    return Grid(gap + transverse(1), transverse(0.5), (1 - np.cos(np.pi * u)) / 4, linear)


@dataclass
class Result:
    bare: complex
    loaded: complex
    slope: complex
    field: np.ndarray
    current: np.ndarray
    residual: float
    iterations: int
    point: bool


def solve(dipole, kernel, c, *, modes=256, degree=6, point=False, cutoff=8192, chi=1, rtol=1e-9):
    if point:
        w = point_matrix(dipole, degree, cutoff)
        expand = np.eye(degree)
        v = (-1.0) ** np.arange(degree)
    else:
        w, expand, v = antenna(dipole, modes, degree, cutoff)
    c = c.reshape(-1, c.shape[-1])
    if degree is not None and not point:
        # Projected polynomial control only.
        c = c @ expand[: c.shape[1]]
    m = c.shape[1]
    factor = 1j * dipole.k / tube.ETA
    responses = np.linalg.solve(w, np.column_stack((v, np.eye(len(v), m))))
    bare = 1 / (v @ responses[:, 0])
    source = c @ responses[:m, 0]
    slope = -factor * bare**2 * (source @ source)

    def apply(field):
        scattered = kernel.apply(field) + factor * (c @ (responses[:m, 1:] @ (c.T @ field)))
        return field - chi * scattered

    operator = LinearOperator((len(source),) * 2, matvec=apply, dtype=complex)
    residuals = []
    e, status = gmres(
        operator, source, rtol=rtol, restart=40, callback=residuals.append, callback_type="pr_norm"
    )
    if status:
        raise ArithmeticError(f"GMRES failed after {status} restarts")
    i = responses[:, 0] + factor * chi * (responses[:, 1:] @ (c.T @ e))
    z = 1 / (v @ i)
    residual = np.linalg.norm(source - apply(e)) / np.linalg.norm(source)
    return Result(
        bare,
        z,
        slope,
        e.reshape((3,) + kernel.grid.shape),
        expand @ i,
        residual,
        len(residuals),
        point,
    )
