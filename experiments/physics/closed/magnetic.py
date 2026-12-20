"""Conventional RWG-tested magnetic trace with the outward normal."""

from ctypes import CDLL, c_int, c_double
from functools import cache
from pathlib import Path
import os
import subprocess
import tempfile
import numpy as np
from ..boundary.body import ETA
from ..boundary.reference import plane


@cache
def _kernel():
    with tempfile.TemporaryDirectory() as d:
        lib = Path(d) / "magnetic.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-O3",
                "-shared",
                "-fPIC",
                "-std=c++17",
                "-fno-math-errno",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                lib,
            ],
            check=True,
        )
        f = CDLL(str(lib)).magnetic

    def ptr(dtype):
        return np.ctypeslib.ndpointer(dtype=dtype, flags="C_CONTIGUOUS")

    buf = ptr(np.float64)
    f.argtypes = [
        c_int,
        buf,
        c_int,
        ptr(np.int32),
        c_double,
        c_double,
        c_int,
        buf,
        c_int,
        buf,
        ptr(np.complex128),
    ]
    f.restype = None
    return f


def magnetic(body):
    q, t = body._outer, body._rule
    m = np.zeros((body.n, body.n), complex)
    _kernel()(
        len(body.xyz), body.xyz, body.n, body.mapping, body.k, body._cutoff, len(q), q, len(t), t, m
    )
    m *= ETA / (4 * np.pi)
    p, a, b = body.xyz.transpose(1, 0, 2)
    normal = np.cross(a - p, b - p)
    area = np.linalg.norm(normal, axis=1) / 2
    unit = np.repeat(normal / (2 * area[:, None]), len(t), axis=0)
    measure = np.repeat((area[:, None] * t[:, 3]).ravel(), 3)
    # body._test already includes the measure in *both* factors.
    gram = body._test @ body._test.multiply(1 / measure).T
    m += ETA * 0.5 * gram.toarray()
    h = plane(body.k, body.points)[1]
    return m, ETA * (body._test @ np.cross(unit, h).ravel())
