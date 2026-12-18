"""Dense mixed Galerkin EFIE for the specific tubes in geometry.py."""

from ctypes import CDLL, c_double, c_int
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import os
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse

from .geometry import Tube

ETA = 376.73


@dataclass
class Solution:
    tube: Tube
    axial: np.ndarray
    hoop: np.ndarray
    weak: np.ndarray
    z: complex
    unknowns: int
    residual: float


@dataclass
class Pairs:
    tube: Tube
    m: int
    order: int
    blocks: np.ndarray


@lru_cache(maxsize=1)
def _kernel():
    """Compile only on the first explicit assembly, in a private temporary path."""
    source = Path(__file__).with_name("integrals.cpp")
    with tempfile.TemporaryDirectory(prefix="nec-neo-tubes-") as build:
        library = Path(build) / "pairs.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-fPIC",
                "-shared",
                "-O3",
                "-fno-math-errno",
                "-fopenmp",
                str(source),
                "-o",
                str(library),
            ],
            check=True,
        )
        fn = CDLL(str(library)).integrate
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    out = np.ctypeslib.ndpointer(dtype=np.complex128, flags="C_CONTIGUOUS, WRITEABLE")
    fn.argtypes = [c_int, real, c_double, c_double, c_int, c_int, real, c_int, real, c_int, out]
    fn.restype = c_int
    return fn


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.stack(((x + 1) * 0.5, w * 0.5))


def integrate(tube, m=2, *, order=8, threads=1):
    """One triangular panel-pair table, shared by all nested angular truncations."""
    if not 0 <= m <= 7 or not 4 <= order <= 20 or threads < 1:
        raise ValueError("unsupported angular order, quadrature or thread count")
    if np.any(tube.length <= 0) or not np.isfinite(tube.length).all():
        raise ValueError("check the axial cuts")
    mesh = np.column_stack(
        (tube.origin, tube.tangent, tube.e1, tube.e2, tube.curvature, tube.length, tube.section)
    )
    assert mesh.shape == (tube.n, 16)
    n = tube.n
    size = 2 * m + 1
    out = np.zeros((n * (n + 1) // 2, 10, size, size), complex)
    high = order + 6
    if _kernel()(
        n, mesh, tube.a, tube.k, m, order, _gauss(order), high, _gauss(high), threads, out
    ):
        raise ValueError("pair rule failed")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite panel integral")
    return Pairs(tube, m, order, out)


def _gram(pairs, dims, start, size):
    """Unpack a reciprocal block for either vectors (3 shapes) or scalars (1)."""
    n = pairs.tube.n
    gram = np.empty((n, dims, size, n, dims, size), complex)
    for i in range(n):
        first = i * (i + 1) // 2
        data = pairs.blocks[first : first + i + 1, start : start + dims * dims, :size, :size]
        gram[i, :, :, : i + 1, :, :] = data.reshape(i + 1, dims, dims, size, size).transpose(
            1, 3, 0, 2, 4
        )
        gram[:i, :, :, i, :, :] = gram[i, :, :, :i, :, :].transpose(2, 3, 4, 0, 1)
    return gram.reshape(n * dims * size, -1)


def _maps(tube, m):
    """Lift shared unknowns to panel moments, separating loops and divergence.

    For nonzero harmonics dI/ds+dH/dphi=k D. Reconstruct aH by angular
    integration from D and the endpoint values. The mean hoop current is
    independent, and only enters the mixed solves (m>0).
    """
    n = tube.n
    size = 2 * m + 1
    ids, cols = np.unique(tube.joint, return_inverse=True)
    count = int((ids >= 0).sum())
    cols = cols.reshape(n, 2) - (len(ids) - count)
    unknowns = (count + (n if m else 0)) * size
    v, s = [], []
    for i in range(n):
        for j in range(size):
            a = (3 * i) * size + j
            d = i * size + j
            extra = count * size + d
            if j:
                partner = j + 1 if j % 2 else j - 1
                coeff = tube.a * (1 if j % 2 else -1) / ((j + 1) // 2)
                h = (3 * i + 2) * size + partner
                v.append((h, extra, coeff * tube.k))
                s.append((d, extra, 1.0))
            elif m:
                v.append((a + 2 * size, extra, 1.0))
            for side, sign in enumerate((-1, 1)):
                if cols[i, side] < 0:
                    continue
                col = cols[i, side] * size + j
                v.append((a + side * size, col, 1.0))
                if j:
                    v.append((h, col, -sign * coeff / tube.length[i]))
                else:
                    s.append((d, col, sign / (tube.k * tube.length[i])))

    def pack(triples, dims):
        rows, cols, values = zip(*triples, strict=True)
        return sparse.csr_matrix((values, (rows, cols)), shape=(dims * size * n, unknowns))

    return pack(v, 3), pack(s, 1)


def _project(geometry, gram):
    return geometry.T @ (gram @ geometry)


def solve(pairs, m=None):
    tube = pairs.tube
    if m is None:
        m = pairs.m
    if not 0 <= m <= pairs.m:
        raise ValueError("requested modes absent")
    size = 2 * m + 1
    v, d = _maps(tube, m)
    rhs = (v[:: 3 * size] + v[size :: 3 * size]).T @ (tube.drive * tube.length / 2)
    vector = _gram(pairs, 3, 0, size)
    scalar = _gram(pairs, 1, 9, size)
    factor = 1j * ETA * tube.k
    matrix = _project(v, vector) - _project(d, scalar)
    matrix *= factor
    # Symmetric equilibration does not change the represented current. Use
    # both triangles for the later residual, including independent self entries.
    scale = 1 / np.sqrt(np.max(abs(matrix), axis=1))
    coeff = scale * linalg.solve(
        (matrix * scale[None, :]) * scale[:, None], rhs * scale, assume_a="sym"
    )
    residual = np.linalg.norm(matrix @ coeff - rhs) / np.linalg.norm(rhs)
    vec, div = v @ coeff, d @ coeff

    def work(moment, g):
        return (moment.conj() * (g @ moment)).reshape(tube.n, -1).sum(axis=-1)

    weak = factor * (work(vec, vector) - work(div, scalar))
    surface = vec.reshape(tube.n, 3, size)
    z = 1 / (rhs @ coeff)
    return Solution(tube, surface[:, :2], surface[:, 2] / tube.a, weak, z, len(coeff), residual)
