"""Solve for the mirror-even current of a centered vertical source on a square."""

from ctypes import CDLL, c_double, c_int
from dataclasses import replace
from functools import cache
from math import pi
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.spatial import cKDTree

from necneo.solvers.joint import integrals, mesh
from necneo.solvers.joint.types import ETA

# Row-vector transforms from x >= y >= 0, fixing the vertical coordinate.
D4 = np.array(
    [
        basis * [x, y, 1]
        for basis in (np.eye(3), np.eye(3)[[1, 0, 2]])
        for x in (1, -1)
        for y in (1, -1)
    ]
)


def eighth(port):
    """Check all triangles and drive vectors before removing mirror-odd modes."""
    full = port.surface
    xyz = full.xyz
    x, y = xyz[:, :, :2].transpose(2, 0, 1)
    keep = ((x >= y - 1e-14) & (y >= -1e-14)).all(axis=1)
    if keep.sum() * 8 != len(keep):
        raise ValueError("expected eight square sectors aligned to both mirrors")
    # Match by center, then check the vertices without assuming any particular
    # winding or order in the full mesh. Every face must occur exactly once.
    images = xyz[keep][None] @ D4[:, None]
    tree = cKDTree(xyz.mean(axis=1))
    _, which = tree.query(images.mean(axis=2))
    if len(np.unique(which)) != len(keep):
        raise ValueError("incomplete D4 orbit")
    diff = images[..., :, None, :] - xyz[which][..., None, :, :]
    if np.max(np.min(np.linalg.norm(diff, axis=-1), axis=-1)) > 1e-13:
        raise ValueError("triangles lack square symmetry")
    if not np.allclose(port.drive[keep] @ D4, port.drive[which], rtol=1e-13, atol=1e-13):
        raise ValueError("asymmetric drive")
    ids, ix = np.unique(full.triangles[keep].ravel(), return_inverse=True)
    # The free sides of this submesh have zero transverse flux by reflection.
    return replace(
        port, surface=mesh.surface(full.points[ids], ix.reshape(-1, 3)), drive=port.drive[keep]
    )


@cache
def _kernel():
    with tempfile.TemporaryDirectory(prefix="nec-square-") as path:
        dest = Path(path) / "sector.so"
        subprocess.run(
            [
                os.environ.get("CXX") or "c++",
                "-std=c++17",
                "-O3",
                "-fno-math-errno",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(dest),
            ],
            check=True,
        )
        fn = CDLL(str(dest)).sector

    def buf(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    real = buf(np.float64, 2)
    fn.argtypes = [
        c_int,
        buf(np.float64, 4),
        c_int,
        buf(np.int32, 2),
        c_double,
        c_int,
        real,
        c_int,
        real,
        buf(np.complex128, 2),
    ]
    fn.restype = c_int
    return fn


def matrix(surface, k, order=12):
    """One sector testing all eight source sectors of the same PEC sheet."""
    xyz, labels, n = integrals._geometry(surface, False)
    images = np.ascontiguousarray(xyz[None] @ D4[:, None])
    outer, smooth = integrals._outer(order), integrals.smooth_rule(6)
    z = np.zeros((n, n), complex)
    code = _kernel()(len(xyz), images, n, labels, k, len(outer), outer, len(smooth), smooth, z)
    if code:
        raise RuntimeError("square sector assembly failed")
    z += z.T
    z *= ETA / (4 * pi)
    return z
