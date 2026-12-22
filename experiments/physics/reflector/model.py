"""Reciprocal coupling of separated Antsolve line currents and an open RWG plate."""

from ctypes import CDLL, c_double, c_int, c_void_p
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from math import pi
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse

import antsolve
from antsolve.model import Model, Wire
from antsolve.solvers.kernels import Integrated
from antsolve.solvers.problem import Conditions, Sampling, Wires

from ...bends import facets, rwg


@lru_cache(maxsize=1)
def _kernels():
    with tempfile.TemporaryDirectory(prefix="nec-reflector-") as tmp:
        lib = Path(tmp) / "reflector.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("kernels.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        dll = CDLL(str(lib))
    real = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    samples = [c_int, c_int, real]
    dll.react.argtypes = [c_double, *samples, *samples, c_void_p, c_void_p]
    dll.project.argtypes = [c_double, *samples, c_int, real, c_void_p, c_void_p]
    dll.react.restype = dll.project.restype = None
    return dll


@dataclass(frozen=True)
class Line:
    hz: float
    center: np.ndarray
    tangent: np.ndarray
    length: np.ndarray
    trial: sparse.csr_matrix
    Z: np.ndarray
    v: np.ndarray

    def samples(self, k, order):
        """Cartesian position, three vector currents and their divergences."""
        t, w = np.polynomial.legendre.leggauss(order)
        h = self.length[:, None] / 2
        s = h * t
        a = s * k
        f = np.stack((np.ones_like(a), np.sin(a), -2 * np.sin(a / 2) ** 2), axis=-1)
        df = np.stack((np.zeros_like(a), np.cos(a), -np.sin(a)), axis=-1) * k
        td = self.tangent[:, None, :]
        pos = self.center[:, None, :] + s[..., None] * td
        J = f[..., None] * td[:, :, None, :]
        return _samples(pos, J, df, h * w)


@dataclass(frozen=True)
class Sheet:
    mesh: facets.Mesh
    inc: sparse.csr_matrix
    Z: np.ndarray

    def samples(self, order):
        """Unit crossing current per edge. Triangle rules integrate the mean."""
        t, w = np.polynomial.legendre.leggauss(order)
        a, b = np.meshgrid((1 + t) / 2, (1 + t) / 2, indexing="ij")
        q = np.stack((a, (1 - a) * b, (1 - a) * (1 - b)), axis=-1).reshape(-1, 3)
        weight = (np.outer(w, w) * (1 - a) / 2).reshape(1, -1)
        v = self.mesh.points[self.mesh.triangles]
        pos = q @ v
        J = (pos[:, :, None, :] - v[:, None, :, :]) / 2
        return _samples(pos, J, np.ones_like(pos), weight)


def _samples(pos, J, div, weight):
    # The two kernels consume records of 15 doubles. The last twelve include
    # the quadrature weights, so E and H need no extra length or area factors.
    items = np.concatenate((J.reshape(*pos.shape[:2], 9), div), axis=-1)
    return np.ascontiguousarray(np.concatenate((pos, items * weight[..., None]), axis=-1))


def _fixture(cache):
    if cache is None:
        dipole = Wire(1, 21, (0, 0, -0.25), (0, 0, 0.25), 0.001)
        return Model((dipole,), ((1, 11, 1),), 299.792458), 11

    from ...solvers.default.programs import programs
    from ...solvers.default.reflector import CASE

    _, _, path, digest = next(item for item in programs(Path(cache)) if item[1] == CASE)
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("unexpected public reflector deck digest")
    bare = b"".join(row for row in data.splitlines(keepends=True) if row[:2] not in (b"SM", b"SC"))
    model = antsolve.parse_program(bare).executions[0].model
    if model.n != 301 or model.wires[-1].tag != 20 or model.sources != ((20, 1, 1),):
        raise ValueError("unexpected wire or feed in the Gray-Hoverman fixture")
    return model, model.n


@lru_cache(maxsize=3)
def _line(subdivisions, cache):
    model, segment = _fixture(cache)
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), subdivisions)
    hz = model.f * 1e6
    wire = Integrated(
        Wires.from_model(model),
        sampling,
        hz,
        conditions=Conditions(jump_positions=()),
        retain=True,
    )
    source = sampling.voltage_on_segment(segment, 1)
    ((index, weights),) = wire._ports((source,))
    if wire.trial.is_sparse:
        raise ValueError("this experiment requires the dense Antsolve line block")
    v = (weights @ wire.mean[index]).real.numpy()
    g = wire.geometry
    trial = sparse.csr_matrix(wire.trial.real.flatten(0, 1).numpy())
    return Line(
        hz,
        (g.center * g.wavelength).numpy(),
        g.direction.numpy(),
        (g.length * g.wavelength).numpy(),
        trial,
        wire.matrix.numpy(),
        v,
    )


@lru_cache(maxsize=2)
def _sheet(hz, n, order, graded, flip, public, focus):
    # Alternating diagonals preserve the two mirror symmetries for even n.
    x = np.linspace(-1, 1, n + 1)
    u = np.sin(pi * x / 2) if graded else x
    # The dipole projects onto y=0. Optionally cluster transverse cuts there too.
    y = u * np.abs(u) if focus else u
    a, b = np.meshgrid(y, u, indexing="ij")
    zero = np.zeros(a.size)
    if public:
        points = np.column_stack([0.4 * a.ravel(), zero, 0.5 * b.ravel()])
    else:
        points = np.column_stack([zero, 0.25 * a.ravel(), 0.25 * b.ravel()])
    i, j = np.indices((n, n)).reshape(2, -1)
    quads = ((n + 1) * i + j)[:, None] + np.array([0, n + 1, n + 2, 1])
    swap = (i + j) % 2 == int(flip)
    quads[swap] = np.roll(quads[swap], -1, axis=1)
    tri = quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    mesh = facets.Mesh(points, tri, np.zeros((len(tri), 3)), hz)
    _, inc, z, _ = rwg.equation(mesh, order=order, degree=6, threads=1)
    return Sheet(mesh, inc, z)


@dataclass(frozen=True)
class Metal:
    line: Line
    sheet: Sheet | None
    Z: np.ndarray
    v: np.ndarray
    k: float

    @property
    def nwire(self):
        return len(self.line.v)

    def solve(self):
        # Preserve the entire native Antsolve matrix, including any asymmetry.
        return linalg.solve(self.Z, self.v)

    def bare(self):
        return Metal(self.line, None, self.line.Z, self.line.v, self.k)


def mutual(k, line, sheet, order, *, motion=None):
    """Weak mutual impedance or its derivative under rigid translation of the sheet."""
    a = line.samples(k, order)
    b = sheet.samples(order)
    if motion is not None:
        motion = np.ascontiguousarray(motion, float).reshape(3)
    z = np.empty((3 * len(a), 3 * len(b)), complex)
    _kernels().react(
        k,
        *a.shape[:2],
        a,
        *b.shape[:2],
        b,
        None if motion is None else motion.ctypes.data,
        z.ctypes.data,
    )
    return (1j * rwg.ETA / (4 * pi * k)) * (line.trial.T @ (z @ sheet.inc))


def assemble(
    subdivisions=1,
    plate=8,
    order=12,
    *,
    cache=None,
    separation=None,
    graded=True,
    flip=False,
    focus=False,
    mutual_order=6,
):
    """Joint dipole by default, or the first public frequency if cache is supplied.

    plate=0 omits the sheet. The n by n grid has two triangles per rectangle.
    order controls singular triangle quadrature, mutual_order the two disjoint bodies.
    """
    if plate < 0 or subdivisions < 1 or mutual_order < 2:
        raise ValueError("invalid resolution")
    line = _line(subdivisions, cache)
    k = 6.283185308 * line.hz / 299.8e6
    if not plate:
        return Metal(line, None, line.Z, line.v, k)
    public = cache is not None
    if public and focus:
        raise ValueError("center grading is specific to the straight dipole")
    if separation is None:
        separation = 0.10 if public else 0.15
    if separation <= (0.0025 if public else 0.001):
        raise ValueError("a separated sheet is required")
    ref = _sheet(line.hz, plate, order, graded, flip, public, focus)
    offset = [0, 0.10 - separation, 0] if public else [-separation, 0, 0]
    m = ref.mesh
    sheet = Sheet(facets.Mesh(m.points + offset, m.triangles, m.drive, m.hz), ref.inc, ref.Z)
    cross = mutual(k, line, sheet, mutual_order)
    Z = np.block([[line.Z, cross], [cross.T, sheet.Z]])
    v = np.r_[line.v, np.zeros(len(sheet.Z))]
    return Metal(line, sheet, Z, v, k)


def _project(k, sources, obs, n, need_e, need_h):
    """Concatenate field matrices for distinct source coefficients."""
    sources = tuple(sources)
    if sum(t.shape[1] for _, t in sources) != n:
        raise ValueError("expected one output column per source coefficient across all blocks")
    for samples, trial in sources:
        if samples.ndim != 3 or samples.shape[2] != 15 or trial.shape[0] != 3 * len(samples):
            raise ValueError("expected three local functions per source and 15 doubles per sample")
    obs = np.ascontiguousarray(obs, float)
    if obs.ndim != 2 or obs.shape[1] != 3 or not np.isfinite(obs).all():
        raise ValueError("expected a finite N by 3 array of separated observations in metres")
    e = np.empty((obs.size, n), complex) if need_e else None
    h = np.empty((obs.size, n), complex) if need_h else None
    first = 0
    for samples, trial in sources:
        cols = slice(first, first + trial.shape[1])
        # Bound temporary storage for local fields and their sparse restriction.
        step = max(1, 200000 // trial.shape[0])
        for start in range(0, len(obs), step):
            points = obs[start : start + step]
            rows = slice(3 * start, 3 * (start + len(points)))
            shape = (points.size, trial.shape[0])
            E = np.empty(shape, complex) if need_e else None
            H = np.empty(shape, complex) if need_h else None
            _kernels().project(
                k,
                *samples.shape[:2],
                samples,
                len(points),
                points,
                E.ctypes.data if need_e else None,
                H.ctypes.data if need_h else None,
            )
            if need_e:
                e[rows, cols] = (-1j * rwg.ETA / (4 * pi * k)) * (E @ trial)
            if need_h:
                h[rows, cols] = (H @ trial) / (4 * pi)
        first += trial.shape[1]
    return e, h


def _sources(metal, order):
    yield metal.line.samples(metal.k, order), metal.line.trial
    if metal.sheet is not None:
        yield metal.sheet.samples(order), metal.sheet.inc


def fields(metal, points_m, order=6):
    """Return E and H operators for separated observations in free space."""
    return _project(metal.k, _sources(metal, order), points_m, len(metal.v), True, True)


def electric(metal, points_m, order=6):
    """Shape (3 * Npoints, Ndof), xyz contiguous, in V/m per A."""
    return _project(metal.k, _sources(metal, order), points_m, len(metal.v), True, False)[0]


def magnetic(metal, points_m, order=6):
    """Shape (3 * Npoints, Ndof), xyz contiguous, in A/m per A."""
    return _project(metal.k, _sources(metal, order), points_m, len(metal.v), False, True)[1]
