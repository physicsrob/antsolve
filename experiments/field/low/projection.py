"""Geometry-only projection of the zero-wavenumber magnetic integration defect."""

from ctypes import CDLL, c_double, c_int
from functools import lru_cache
from math import pi
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from antsolve.solvers.joint import integrals
from antsolve.solvers.joint.types import ETA
from ..wall.loops import loops


@lru_cache(maxsize=1)
def _kernel():
    src = Path(__file__).with_name("loops.cpp").resolve()
    native = src.parents[3] / "antsolve" / "solvers" / "joint"
    with tempfile.TemporaryDirectory() as d:
        dest = Path(d) / "projection.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-fPIC",
                "-shared",
                "-I",
                str(native),
                str(src),
                "-o",
                str(dest),
            ],
            check=True,
        )
        fn = CDLL(str(dest)).loop_terms

    def buf(dtype, rank):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=rank, flags="C_CONTIGUOUS,ALIGNED")

    table = buf(np.float64, 2)
    fn.argtypes = [
        c_int,
        buf(np.float64, 3),
        buf(np.int32, 2),
        c_int,
        c_int,
        table,
        c_double,
        c_int,
        table,
        c_int,
        table,
        table,
        buf(np.complex128, 3),
    ]
    fn.restype = c_int
    return fn


def terms(surface, waves, order, cutoff=2.0):
    """Static V.T K0 V and weak dynamic loop integrals, one medium at a time."""
    xyz, _, _ = integrals._geometry(surface, True)
    vertices = len(surface.points)
    if vertices > 8192 or len(waves) > 16 or not waves:
        raise ValueError("use a small pilot geometry and list of media")
    faces = np.ascontiguousarray(surface.triangles, dtype=np.int32)
    params = np.asarray([(k, complex(e).real, complex(e).imag) for k, e in waves], dtype=np.float64)
    if not (np.isfinite(params).all() and np.all(params[:, :2] > 0) and np.all(params[:, 2] <= 0)):
        raise ValueError("expected positive k, positive permittivity and nonnegative loss")
    q = integrals._outer(order)
    r = integrals.smooth_rule(6)
    static = np.zeros((vertices, vertices))
    weak = np.zeros((len(waves), vertices, vertices), np.complex128)
    status = _kernel()(
        len(xyz),
        xyz,
        faces,
        vertices,
        len(params),
        params,
        cutoff,
        len(q),
        q,
        len(r),
        r,
        static,
        weak,
    )
    if status or not np.isfinite(static).all() or not np.isfinite(weak).all():
        raise ArithmeticError("loop integration failed")
    return static * (ETA / (4 * pi)), weak * (ETA / (4 * pi))


def lift(v, defect):
    """Minimum-Frobenius symmetric correction on the physical edge coefficients.

    Ground one vertex in the graph Laplacian. The discarded constant scalar
    creates zero current. Two solves supply the minimum-norm right inverse.
    """
    x = v[:, 1:]
    laplacian = x.T @ x
    y = np.linalg.solve(laplacian, defect[1:, 1:])
    d = np.linalg.solve(laplacian, y.T).T
    # Equivalent to x @ d @ x.T. Each edge uses just its two vertices.
    d = np.pad(d, ((1, 0), (1, 0)))
    head, tail = v.argmax(axis=1), v.argmin(axis=1)
    rows = d[head] - d[tail]
    delta = rows[:, head] - rows[:, tail]
    return (delta + delta.T) * 0.5


def corrected(a, delta):
    """A has two medium contributions. delta is the static defect for one."""
    n = len(delta)
    out = a.copy()
    out[:n, n:] -= 2 * delta
    out[n:, :n] += 2 * delta
    return out


def correction(surface, waves, order):
    v = loops(surface)
    static, weak = terms(surface, waves, order)
    return v, lift(v, static), weak
