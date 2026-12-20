"""A straight faceted dipole with an optional separated square PEC plate."""

from ctypes import CDLL, c_int, c_double, c_void_p
from dataclasses import dataclass
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse

from ...bends import facets, rwg


@dataclass(frozen=True)
class Metal:
    """Real edge bases. An edge coefficient is total signed crossing current in A."""

    mesh: facets.Mesh
    inc: sparse.csr_matrix  # signed half-edges by global edge
    Z: np.ndarray
    v: np.ndarray  # 1 V peak drive
    k: float
    nwire: int
    tube_faces: int

    def solve(self):
        """Complex edge currents. The peak feed current for 1 V is v @ solve()."""
        return linalg.solve(self.Z, self.v, assume_a="sym")

    def bare(self):
        """Remove the plate by taking the leading submatrix on the same wire."""
        m, n = self.tube_faces, self.nwire
        tri = self.mesh.triangles[:m]
        mesh = facets.Mesh(
            self.mesh.points[: tri.max() + 1], tri, self.mesh.drive[:m], self.mesh.hz
        )
        return Metal(mesh, self.inc[: 3 * m, :n], self.Z[:n, :n], self.v[:n], self.k, n, m)


def square(n, *, graded=True, flip=False):
    """Half-metre square, normal along +x. Alternate diagonals for mirror symmetry."""
    if n < 1:
        raise ValueError("positive number of cells required")
    t = np.linspace(-1, 1, n + 1)
    grid = 0.25 * (np.sin(np.pi * t / 2) if graded else t)
    y, z = np.meshgrid(grid, grid, indexing="ij")
    points = np.column_stack([np.full(y.size, -0.15), y.ravel(), z.ravel()])
    i, j = np.indices((n, n)).reshape(2, -1)
    a = (n + 1) * i + j
    quads = a[:, None] + np.array([0, n + 1, n + 2, 1])
    swap = (i + j) % 2 == int(flip)
    quads[swap] = np.roll(quads[swap], -1, axis=1)
    tri = quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    return points, tri


def assemble(level=1, around=8, plate=8, order=12, *, degree=6, graded=True, flip=False):
    """Use plate=0 to omit the reflector, or N for an N by N square grid."""
    tube = facets.straight(level=level, around=around)
    mesh = tube
    if plate:
        p, t = square(plate, graded=graded, flip=flip)
        mesh = facets.Mesh(
            np.vstack([tube.points, p]),
            np.vstack([tube.triangles, t + len(tube.points)]),
            np.vstack([tube.drive, np.zeros((len(t), 3))]),
            tube.hz,
        )
    k, inc, z, v = rwg.equation(mesh, order=order, degree=degree)
    # rwg.edges sorts edge endpoint numbers. The disjoint sheet is last.
    m = len(tube.triangles)
    n = inc.shape[1] - (3 * plate**2 - 2 * plate)
    if inc[: 3 * m, n:].nnz or inc[3 * m :, :n].nnz or v[n:].any():
        raise ValueError("invalid partition between metal objects")
    return Metal(mesh, inc, z, v, k, n, m)


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory(prefix="nec-plate-") as tmp:
        name = Path(tmp) / "plate.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("fields.cpp")),
                "-o",
                str(name),
            ],
            check=True,
        )
        project = CDLL(str(name)).project
    real = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    indices = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    project.argtypes = [
        c_int,
        real,
        indices,
        c_int,
        c_int,
        real,
        c_int,
        real,
        c_double,
        c_double,
        c_void_p,
        c_void_p,
    ]
    project.restype = None
    return project


@lru_cache(maxsize=12)
def _quad(order):
    """Unclustered tensor Gauss integration over a collapsed unit square."""
    if order < 2:
        raise ValueError("at least two points per coordinate required")
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((1 + x) / 2, (1 + x) / 2, indexing="ij")
    b = np.stack((u, (1 - u) * v, (1 - u) * (1 - v), (1 - u) * np.outer(w, w) / 2), axis=2)
    return b.reshape(-1, 4)


def _project(metal, points_m, order, need_e, need_h):
    obs = np.ascontiguousarray(points_m, dtype=np.float64)
    if obs.ndim != 2 or obs.shape[1] != 3 or not np.isfinite(obs).all():
        raise ValueError("expected N by 3 finite observation points in metres")
    xyz = np.ascontiguousarray(metal.mesh.points[metal.mesh.triangles], dtype=np.float64)
    n = len(metal.v)
    signed = metal.inc @ np.arange(1, n + 1)
    labels = np.ascontiguousarray(signed, dtype=np.int32)
    if labels.size != 3 * len(xyz) or np.any(np.abs(signed) > n):
        raise ValueError("invalid signed edge numbering")
    q = _quad(order)
    e = np.zeros((obs.size, n), complex) if need_e else None
    h = np.zeros((obs.size, n), complex) if need_h else None
    _kernel()(
        len(xyz),
        xyz,
        labels,
        n,
        len(obs),
        obs,
        len(q),
        q,
        metal.k,
        rwg.ETA,
        e.ctypes.data if need_e else None,
        h.ctypes.data if need_h else None,
    )
    return e, h


def fields(metal, points_m, order=6):
    """Return E and H operators for separated observations, xyz contiguous."""
    return _project(metal, points_m, order, True, True)


def electric(metal, points_m, order=6):
    """(3 * Npoints, Nedges) matrix in V/m per edge ampere."""
    return _project(metal, points_m, order, True, False)[0]


def magnetic(metal, points_m, order=6):
    """(3 * Npoints, Nedges) matrix in A/m per edge ampere."""
    return _project(metal, points_m, order, False, True)[1]
