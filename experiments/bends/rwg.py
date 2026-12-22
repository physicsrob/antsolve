"""Second, faceted-surface EFIE control with edge currents and open rims."""

from ctypes import CDLL, c_int, c_double
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from math import pi
import os
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse

from . import fields

ETA = 376.73


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory(prefix="antsolve-triangles-") as path:
        lib = Path(path) / "triangle.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-fopenmp",
                "-O3",
                "-fno-math-errno",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        fn = CDLL(str(lib)).fill

    def buf(t):
        return np.ctypeslib.ndpointer(dtype=t, flags="C_CONTIGUOUS")

    real = buf(np.float64)
    fn.argtypes = [
        c_int,
        real,
        c_int,
        buf(np.int32),
        c_double,
        c_double,
        c_int,
        real,
        c_int,
        real,
        c_int,
        buf(np.complex128),
    ]
    fn.restype = None
    return fn


def _rule(n):
    """Smooth clustering at all edges of a collapsed square, normalized area."""
    x, w = np.polynomial.legendre.leggauss(n)
    u = (x + 1) * 0.5
    w = w * 3 * u * (1 - u)
    u = u * u * (3 - 2 * u)
    a, b = np.meshgrid(u, u, indexing="ij")
    weight = np.outer(w, w) * 2 * (1 - a)
    return np.stack(((1 - a) * (1 - b), (1 - a) * b, a, weight), axis=2).reshape(-1, 4)


def _smooth(degree):
    """Symmetric triangle cubature. Coordinates are barycentric."""
    if degree == 5:
        rows = [(1 / 3, 1 / 3, 1 / 3, 0.225)]
        pairs = [(0.470142064105115, 0.132394152788506), (0.101286507323456, 0.125939180544827)]
    elif degree == 6:
        x, y, z = 0.636502499121399, 0.310352451033785, 0.053145049844816
        rows = [
            (a, b, c, 0.082851075618374)
            for a, b, c in [(x, y, z), (y, z, x), (z, x, y), (x, z, y), (z, y, x), (y, x, z)]
        ]
        pairs = [(0.063089014491502, 0.050844906370207), (0.249286745170910, 0.116786275726379)]
    else:
        raise ValueError("choose degree 5 or 6")
    for b, w in pairs:
        a = 1 - 2 * b
        rows.extend([(a, b, b, w), (b, a, b, w), (b, b, a, w)])
    return np.array(rows)


def edges(triangles):
    """Opposite vertex i has one signed unknown across the other two vertices."""
    a, b = np.roll(triangles, -1, axis=1), np.roll(triangles, -2, axis=1)
    ids = np.stack((np.minimum(a, b), np.maximum(a, b)), axis=-1)
    _, index, count = np.unique(ids.reshape(-1, 2), axis=0, return_inverse=True, return_counts=True)
    if count.max() > 2:
        raise ValueError("nonmanifold edge")
    internal = count == 2
    number = internal.cumsum() * internal
    labels = number[index.ravel()].reshape(a.shape) * np.sign(a - b)
    mapping = np.ascontiguousarray(labels, dtype=np.int32)
    cols = labels.ravel()
    active = np.flatnonzero(cols)
    inc = sparse.csr_matrix(
        (np.sign(cols[active]).astype(float), (active, abs(cols[active]) - 1)),
        shape=(cols.size, internal.sum()),
    )
    if np.any(inc.sum(axis=0)):
        raise ValueError("inconsistent facet orientations")
    return mapping, inc


def _assemble(vertices, map_, n, k, order, degree, cutoff, threads):
    outer = _rule(order)
    rule = _smooth(degree)
    raw = np.zeros((3 * len(vertices), n), complex)
    _kernel()(
        len(vertices),
        vertices,
        n,
        map_,
        k,
        cutoff,
        len(outer),
        outer,
        len(rule),
        rule,
        threads,
        raw,
    )
    raw *= 1j * ETA / (4 * pi * k)
    return raw


def equation(mesh, *, order=12, degree=5, cutoff=2.0, threads=1):
    if order < 4 or threads < 1 or cutoff < 1.0:
        raise ValueError("invalid assembly settings")
    k = 6.283185308 * mesh.hz / 299.8e6
    xyz = np.ascontiguousarray(mesh.points[mesh.triangles], dtype=np.float64)
    mapping, inc = edges(mesh.triangles)
    raw = _assemble(xyz, mapping, inc.shape[1], k, order, degree, cutoff, threads)
    upper = inc.T @ raw
    del raw
    rhs = 0.5 * np.einsum("ijk,ik->ij", xyz.mean(axis=1, keepdims=True) - xyz, mesh.drive)
    return k, inc, upper + upper.T, inc.T @ rhs.ravel()


@dataclass
class Currents:
    k: float
    z: complex
    residual: float
    unknowns: int
    outgoing: np.ndarray


def unrestricted(system):
    """Solve in the full edge space, allowing reuse of the assembled matrix."""
    k, inc, matrix, rhs = system
    solution = linalg.solve(matrix, rhs, assume_a="sym")
    residual = np.linalg.norm(matrix @ solution - rhs) / np.linalg.norm(rhs)
    outgoing = (inc @ solution).reshape(-1, 3)
    return Currents(k, 1 / (rhs @ solution), residual, len(solution), outgoing)


def solve(mesh, **options):
    return unrestricted(equation(mesh, **options))


def elements(mesh, outgoing, degree=6):
    """Independent triangle quadrature of surface current for radiation checks."""
    tri = mesh.points[mesh.triangles]
    q = _smooth(degree)
    x = q[:, :3] @ tri
    j = 0.5 * np.einsum("if,iqfj->iqj", outgoing, x[:, :, None, :] - tri[:, None, :, :])
    return x.reshape(-1, 3), (j * q[None, :, 3, None]).reshape(-1, 3)


def observe(mesh, currents, phi90=pi / 2):
    theta, phi, w = fields.sphere(12)
    sources = elements(mesh, currents.outgoing)
    values = fields.field(currents.k, sources, np.r_[pi / 2, pi / 4, theta], np.r_[phi90, 0, phi])
    rad = fields.norm2(values[2:], w) / (2 * ETA)
    accepted = 0.5 * (1 / currents.z).real
    out = dict(accepted_w=accepted, radiated_w=rad, defect_pp=100 * (rad / accepted - 1))
    for angle, vec in zip((90, 45), values[:2], strict=True):
        for d, c in zip(("theta", "phi"), vec, strict=True):
            out[f"{d}{angle}_real_v"] = c.real
            out[f"{d}{angle}_imag_v"] = c.imag
    return out, values[2:]
