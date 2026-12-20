"""Electric-field integral equation for a rod welded to a cube on a PEC plane."""

from ctypes import CDLL, c_double, c_int
from dataclasses import dataclass
from functools import lru_cache
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse

from ...bends import rwg

# x >= y >= 0 is a fundamental sector of the isolated centered box.
Y_MIRROR = np.diag([1, -1, 1])
GROUND = np.diag([1, 1, -1])
QUADRANT = np.array([np.eye(3), np.eye(3)[[1, 0, 2]]])
HALF = np.concatenate((QUADRANT, QUADRANT @ np.diag([-1, 1, 1])))
FULL = np.concatenate((HALF, HALF @ Y_MIRROR))


@dataclass(frozen=True)
class Case:
    half_width: int = 4  # half the number of cuts across a wall
    height: int = 8
    rings: int = 4  # extra circular rings before joining the square roof grid
    axial: int = 32
    sides: int = 8
    radius_mm: float = 0.8
    lift_mm: float = 0
    dipole: bool = False
    flip: bool = False
    mhz: int = 1140
    order: int = 12
    degree: int = 6
    audit: bool = False

    def __post_init__(self):
        if self.axial % 16 or self.axial < 16 or self.sides % 8 or self.sides < 8:
            raise ValueError("use positive multiples of 16 axial intervals and 8 sides")
        if min(self.half_width, self.height, self.rings) < 1 or self.order < 6:
            raise ValueError("invalid mesh or quadrature order")

    @property
    def k(self):
        return 6.283185308 * self.mhz / 299.8


def _tube(c, x, z, count):
    # Length in mm. Grade the first and last 7.5 mm bands toward their ends.
    t = np.linspace(0, 60, c.axial + 1)
    end = t[: c.axial // 8 + 1] / 7.5
    head = 7.5 * end**1.5
    t[: len(head)] = head
    t[-len(head) :] = 60 - head[::-1]
    a = 2 * np.pi * np.arange(count + 1) / c.sides
    ring = c.radius_mm * np.column_stack((np.cos(a), np.sin(a), np.zeros_like(a)))
    points = ring[None] + [x, 0, z] + t[:, None, None] * [0, 0, 1]
    quads = np.stack((points[:-1, :-1], points[:-1, 1:], points[1:, 1:], points[1:, :-1]), axis=2)
    return _split(quads, c.flip), ring


def _split(quads, flip):
    cells = np.reshape(quads, (-1, 4, 3))
    if flip:
        cells = np.roll(cells, -1, axis=1)
    return cells[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3, 3)


def _box(c, ring):
    # Grading at the convex roof edge and vertical corners.
    x = 50 * (1 - np.linspace(1, 0, c.half_width + 1) ** 1.5)
    z = 100 * (1 - np.linspace(1, 0, c.height + 1) ** 1.5)
    walls = [
        [(50, u, p), (50, v, p), (50, v, q), (50, u, q)]
        for u, v in zip(x, x[1:])
        for p, q in zip(z, z[1:])
    ]
    tri = list(_split(walls, c.flip))
    for i in range(1, c.half_width):
        p, q = x[i : i + 2]
        for j in range(i):
            u, v = x[j : j + 2]
            tri.extend(_split([(p, u, 100), (q, u, 100), (q, v, 100), (p, v, 100)], c.flip))
        tri.append([(p, p, 100), (q, p, 100), (q, q, 100)])

    # Extend the hole to a circular mesh, then join to the first grid cell.
    radii = np.geomspace(c.radius_mm, 0.7 * x[1], c.rings + 1)
    if radii[1] <= radii[0]:
        raise ValueError("the local mesh must fit inside the first square")
    arcs = ring[None] * (radii[:, None, None] / c.radius_mm) + [0, 0, 100]
    for u, v in zip(arcs, arcs[1:]):
        tri.extend(_split(np.stack((u[:-1], v[:-1], v[1:], u[1:]), 1), c.flip))
    p, q = (x[1], 0, 100), (x[1], x[1], 100)
    mid = (len(ring) - 1 + int(c.flip)) // 2
    tri.append([arcs[-1, mid], p, q])
    for j, (u, v) in enumerate(zip(arcs[-1], arcs[-1, 1:])):
        tri.append([u, p if j < mid else q, v])
    if c.lift_mm:
        for u, v in zip(arcs[0], arcs[0, 1:]):
            tri.append([(0, 0, 100), u, v])
    return np.array(tri)


@dataclass(frozen=True)
class Mesh:
    vertices: np.ndarray  # triangle, local vertex, xyz in metres
    labels: np.ndarray  # signed edge numbers, starting at 1
    inc: sparse.csr_matrix
    copies: np.ndarray  # row-vector transformations above the plane
    drive: np.ndarray  # coefficient of impressed axial E per face and port
    part: np.ndarray  # 0 box, 1 rod, 2 separate dipole

    @property
    def rhs(self):
        z = self.vertices[:, :, 2]
        axial = (z.mean(axis=1, keepdims=True) - z) / 2
        return self.inc.T @ (axial[:, :, None] * self.drive[:, None]).reshape(len(z) * 3, -1)

    @property
    def images(self):
        return np.concatenate((self.copies, self.copies @ GROUND))

    @property
    def rim(self):
        # A bonded edge belongs to both the tube and the roof.
        touches = abs(self.inc).T @ np.repeat(self.part == 1, 3).astype(float)
        return np.flatnonzero(touches == 1)


def mesh(c, half=False):
    """Build an eighth of the antenna or a half with an off-axis receiver."""
    rod, ring = _tube(c, 0, 100 + c.lift_mm, c.sides // 8)
    box = _box(c, ring)
    xyz = np.concatenate((box, rod))
    part = np.repeat([0, 1], [len(box), len(rod)])
    copies = FULL
    if half or c.dipole:
        # Retain exterior facet orientation across each mirror.
        xyz = np.concatenate([xyz[:, ::-1] @ g if np.linalg.det(g) < 0 else xyz @ g for g in HALF])
        part = np.tile(part, 4)
        copies = np.array([np.eye(3), Y_MIRROR])
    if c.dipole:
        probe, _ = _tube(c, 75, 115, c.sides // 2)
        xyz = np.concatenate((xyz, probe))
        part = np.r_[part, np.full(len(probe), 2)]

    xyz *= 1e-3
    # Weld coincident vertices before building signed RWG incidence.
    points, indices = np.unique(xyz.reshape(-1, 3).round(14), axis=0, return_inverse=True)
    faces = indices.reshape(-1, 3)
    xyz = points[faces]
    labels, inc = rwg.edges(faces)
    # The lower wall continues into its PEC image. Each matching image has
    # the opposite outgoing coefficient and hence no line charge at z=0.
    zero = xyz[:, :, 2] == 0
    foot = np.roll(zero, -1, axis=1) & np.roll(zero, -2, axis=1)
    labels[foot] = inc.shape[1] + 1 + np.arange(foot.sum())
    inc = sparse.hstack((inc, sparse.eye(len(faces) * 3, format="csc")[:, foot.ravel()]), "csr")
    # Whole triangles are excited because all drive endpoints are mesh cuts.
    h = 1000 * xyz[:, :, 2].mean(axis=1)
    drive = [(part == 1) & (abs(h - (100 + c.lift_mm + d)) < 3.75) for d in (3.75, 26.25, 41.25)]
    if c.dipole:
        drive.append((part == 2) & (abs(h - 145) < 3.75))
    return Mesh(xyz, labels, inc, copies, np.stack(drive, axis=1) / 0.0075, part)


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory(prefix="nec-bond-") as path:
        dst = Path(path) / "images.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_name("images.cpp")),
                "-o",
                str(dst),
            ],
            check=True,
        )
        dll = CDLL(str(dst))
        fn = dll.sector

    def buf(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, flags="C_CONTIGUOUS")

    real = buf(np.float64)
    fn.argtypes = [
        c_int,
        c_int,
        real,
        c_int,
        buf(np.int32),
        c_double,
        c_int,
        real,
        c_int,
        real,
        c_int,
        buf(np.complex128),
    ]
    fn.restype = None
    return dll


def matrix(c, m):
    xyz = np.ascontiguousarray(m.vertices[None] @ m.images[:, None])
    n = m.inc.shape[1]
    z = np.zeros((n, n), complex)
    q, smooth = rwg._rule(c.order), rwg._smooth(c.degree)
    _kernel().sector(
        len(m.vertices),
        len(xyz),
        xyz,
        n,
        m.labels,
        c.k,
        len(q),
        q,
        len(smooth),
        smooth,
        c.audit,
        z,
    )
    if not c.audit:
        z += z.T
    z *= 1j * rwg.ETA / (4 * np.pi * c.k)
    return z


def solve(c, m):
    z = matrix(c, m)
    rhs = m.rhs
    currents = linalg.solve(z, rhs, assume_a="gen" if c.audit else "sym")
    y = len(m.copies) * (rhs.T @ currents)
    return y, currents


def radiation(c, m, currents, *, polar=12, azimuth=32, order=4):
    """Upper-hemisphere radiation Gram matrix in S, with both polarizations.

    Independently integrate each solved vector current over the triangular
    faces by tensor Gauss quadrature. No charge or impedance data enter.
    """
    # Transform a unit square to barycentric coordinates with normalized areas.
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((1 + x) / 2, (1 + x) / 2, indexing="ij")
    bary = np.stack((1 - u, u * v, u * (1 - v)), axis=2).reshape(-1, 3)
    weights = (np.outer(w, w) * u / 2).ravel()
    pos = bary @ m.vertices
    out = (m.inc @ currents).reshape(len(pos), 3, -1)
    mom = np.einsum("tfp,tqfi,q->tqip", out, pos[:, :, None] - m.vertices[:, None], weights / 2)
    current = mom.reshape(pos.size // 3, -1)
    pos = pos.reshape(-1, 3)

    # Uniform azimuth midpoints. The angular grid can be folded by the same
    # mirrors as the mesh, since no azimuthal ray lies on a symmetry plane.
    if azimuth % len(m.copies):
        raise ValueError("the number of azimuths must tile the angular sectors")
    n = azimuth // len(m.copies)
    mu, w = np.polynomial.legendre.leggauss(polar)
    mu = np.repeat((1 + mu) / 2, n)
    phi = np.tile((np.arange(n) + 0.5) * (2 * np.pi / azimuth), polar)
    angular = np.repeat(w * np.pi / n, n)
    s = np.sqrt(1 - mu**2)
    rays = np.stack((s * np.cos(phi), s * np.sin(phi), mu), 1)
    field = np.zeros((len(rays), 3, currents.shape[1]), complex)
    # Rotate the observation directions instead of materializing all images.
    step = max(1, 500_000 // len(pos))
    for transform in m.images:
        for start in range(0, len(rays), step):
            take = slice(start, start + step)
            phase = np.exp(1j * c.k * ((rays[take] @ transform.T) @ pos.T))
            value = (phase @ current).reshape(len(phase), 3, -1)
            field[take] += transform[2, 2] * (transform.T @ value)
    field -= rays[:, :, None] * np.einsum("ti,tip->tp", rays, field)[:, None, :]
    gram = np.einsum("t,tip,tiq->pq", angular, field.conj(), field)
    return rwg.ETA * (c.k / (4 * np.pi)) ** 2 * gram
