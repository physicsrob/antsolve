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
    bubble: np.ndarray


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
    with tempfile.TemporaryDirectory(prefix="antsolve-tubes-") as build:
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
        lib = CDLL(str(library))
        fn = lib.integrate
    real = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    out = np.ctypeslib.ndpointer(dtype=np.complex128, flags="C_CONTIGUOUS, WRITEABLE")
    fn.argtypes = [c_int, real, c_double, c_double, c_int, c_int, real, c_int, real, c_int, out]
    fn.restype = c_int
    fn.rectangular = lib.rectangular
    fn.rectangular.argtypes = [c_int, real, *fn.argtypes]
    fn.rectangular.restype = c_int
    return fn


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.stack(((x + 1) * 0.5, w * 0.5))


def _mesh(tube, m, order, threads):
    if not 0 <= m <= 7 or not 4 <= order <= 20 or threads < 1:
        raise ValueError("unsupported angular order, quadrature or thread count")
    if np.any(tube.length <= 0) or not np.isfinite(tube.length).all():
        raise ValueError("check the axial cuts")
    mesh = np.column_stack(
        (tube.origin, tube.tangent, tube.e1, tube.e2, tube.curvature, tube.length, tube.section)
    )
    assert mesh.shape == (tube.n, 16)
    return mesh


def _cross_rows(tests, tube, m, *, order=8, threads=1):
    """Green blocks for independently cut test panels on the same sections."""
    if tests.k != tube.k or tests.a != tube.a:
        raise ValueError("wavenumber and wire radius must match")
    rows = _mesh(tests, m, order, threads)
    mesh = _mesh(tube, m, order, threads)
    size = 2 * m + 1
    block = (3 * size + 1) ** 2 + (size + 1) ** 2
    high = order + 6
    chunk = max(1, 2**23 // (block * tube.n))
    for i in range(0, tests.n, chunk):
        part = rows[i : i + chunk]
        out = np.zeros((len(part), tube.n, block), complex)
        if _kernel().rectangular(
            len(part),
            part,
            tube.n,
            mesh,
            tube.a,
            tube.k,
            m,
            order,
            _gauss(order),
            high,
            _gauss(high),
            threads,
            out,
        ):
            raise ValueError("test rule failed")
        if not np.isfinite(out).all():
            raise ArithmeticError("nonfinite test integral")
        yield slice(i, i + len(part)), out


def integrate(tube, m=2, *, order=8, threads=1):
    """One triangular panel-pair table, shared by all nested angular truncations."""
    mesh = _mesh(tube, m, order, threads)
    n = tube.n
    size = 2 * m + 1
    out = np.zeros((n * (n + 1) // 2, (3 * size + 1) ** 2 + (size + 1) ** 2), complex)
    high = order + 6
    if _kernel()(
        n, mesh, tube.a, tube.k, m, order, _gauss(order), high, _gauss(high), threads, out
    ):
        raise ValueError("pair rule failed")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite panel integral")
    return Pairs(tube, m, order, out)


def _gram(pairs, dims, size, quad):
    """Unpack a reciprocal block for vectors or scalars with optional mean bubble."""
    n = pairs.tube.n
    stride = 2 * pairs.m + 1
    raw = dims * stride + 1
    start = 0 if dims == 3 else (3 * stride + 1) ** 2
    ids = (stride * np.arange(dims)[:, None] + np.arange(size)).ravel()
    if quad:
        ids = np.r_[ids, raw - 1]
    gram = np.empty((n, len(ids), n, len(ids)), complex)
    for i in range(n):
        first = i * (i + 1) // 2
        data = pairs.blocks[first : first + i + 1, start : start + raw**2].reshape(-1, raw, raw)
        gram[i, :, : i + 1, :] = data[:, ids[:, None], ids].transpose(1, 0, 2)
        gram[:i, :, i, :] = gram[i, :, :i, :].transpose(1, 2, 0)
    return gram.reshape(n * len(ids), -1)


def _maps(tube, m, quad):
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
    end = (count + (n if m else 0)) * size
    unknowns = end + quad * n
    vs = 3 * size + quad
    ds = size + quad
    v, s = [], []
    for i in range(n):
        if quad:
            v.append((i * vs + 3 * size, end + i, 1.0))
            s.append((i * ds + size, end + i, 4 / (tube.k * tube.length[i])))
        for j in range(size):
            a = i * vs + j
            d = i * ds + j
            extra = (count + i) * size + j
            if j:
                partner = j + 1 if j % 2 else j - 1
                coeff = tube.a * (1 if j % 2 else -1) / ((j + 1) // 2)
                h = i * vs + 2 * size + partner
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
        return sparse.csr_matrix((values, (rows, cols)), shape=((dims * size + quad) * n, unknowns))

    return pack(v, 3), pack(s, 1)


def _project(geometry, gram):
    return geometry.T @ (gram @ geometry)


def solve(pairs, m=None, *, quadratic=True, angular_panels=None):
    tube = pairs.tube
    if m is None:
        m = pairs.m
    if not 0 <= m <= pairs.m:
        raise ValueError("requested modes absent")
    size = 2 * m + 1
    v, d = _maps(tube, m, quadratic)
    stride = 3 * size + quadratic
    if angular_panels is not None:
        # Eliminate every column that would create a nonuniform axial
        # current or *any* hoop current outside the selected panels. A
        # shared endpoint on their boundary keeps just its mean current.
        selected = np.asarray(angular_panels, dtype=bool)
        if selected.shape != (tube.n,):
            raise ValueError("expected a mask on the axial panels")
        outside = np.broadcast_to(~selected[:, None], (tube.n, stride)).copy()
        outside[:, [0, size]] = False
        if quadratic:
            outside[:, -1] = False
        keep = np.ones(v.shape[1], dtype=bool)
        keep[v[outside.ravel()].indices] = False
        v, d = v[:, keep], d[:, keep]
    test = (v[::stride] + v[size::stride]) * 0.5
    if quadratic:
        test = test + v[3 * size :: stride] * (2 / 3)
    rhs = test.T @ (tube.drive * tube.length)
    vector = _gram(pairs, 3, size, quadratic)
    scalar = _gram(pairs, 1, size, quadratic)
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
    panel = vec.reshape(tube.n, stride)
    surface = panel[:, : 3 * size].reshape(tube.n, 3, size)
    bubble = panel[:, -1] if quadratic else np.zeros(tube.n, complex)
    z = 1 / (rhs @ coeff)
    return Solution(
        tube, surface[:, :2], surface[:, 2] / tube.a, weak, z, len(coeff), residual, bubble
    )
