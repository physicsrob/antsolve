"""Triangle self interactions for the coupled surface formulation.

These matrices use the electric field and, on a transmission boundary,
the scaled magnetic field. Uniform permittivity is relative to air. Only
the dielectric interior needs a material derivative. Rigid translation
of a body leaves its self interactions unchanged.
"""

from ctypes import c_double, c_int
from functools import lru_cache
from math import pi
from numbers import Integral, Real

import numpy as np

from ._native import library
from .types import ETA, Surface


@lru_cache(maxsize=1)
def _kernel():
    fn = library("_integrals").self_matrix

    def buf(dtype, ndim):
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim, flags="C_CONTIGUOUS,ALIGNED")

    rule = buf(np.float64, 2)
    fn.argtypes = [
        c_int,
        buf(np.float64, 3),
        c_int,
        buf(np.int32, 2),
        c_double,
        c_double,
        c_double,
        c_double,
        c_int,
        rule,
        c_int,
        rule,
        c_int,
        c_int,
        buf(np.complex128, 2),
        c_int,
        buf(np.int32, 2),
        buf(np.float64, 2),
    ]
    fn.restype = c_int
    return fn


def _order(value):
    if not isinstance(value, Integral) or not 4 <= value <= 64:
        raise ValueError("triangle quadrature order must be an integer between 4 and 64")
    return int(value)


def _outer(order):
    """Gauss rule on a collapsed square, with cubic clustering at edges."""
    x, w = np.polynomial.legendre.leggauss(_order(order))
    u = (x + 1) * 0.5
    w = w * 3 * u * (1 - u)
    u = u * u * (3 - 2 * u)
    a, b = np.meshgrid(u, u, indexing="ij")
    weight = np.outer(w, w) * 2 * (1 - a)
    return np.stack(((1 - a) * (1 - b), (1 - a) * b, a, weight), axis=2).reshape(-1, 4)


def smooth_rule(degree=6):
    """Symmetric triangle cubature in barycentric coordinates with unit total weight."""
    if not isinstance(degree, Integral) or degree not in (5, 6):
        raise ValueError("choose degree 5 or 6")
    if degree == 5:
        rows = [(1 / 3, 1 / 3, 1 / 3, 0.225)]
        pairs = [(0.470142064105115, 0.132394152788506), (0.101286507323456, 0.125939180544827)]
    else:
        x, y, z = 0.636502499121399, 0.310352451033785, 0.053145049844816
        rows = [
            (a, b, c, 0.082851075618374)
            for a, b, c in [(x, y, z), (y, z, x), (z, x, y), (x, z, y), (z, y, x), (y, x, z)]
        ]
        pairs = [(0.063089014491502, 0.050844906370207), (0.249286745170910, 0.116786275726379)]
    for b, w in pairs:
        a = 1 - 2 * b
        rows.extend([(a, b, b, w), (b, a, b, w), (b, b, a, w)])
    return np.array(rows)


def _geometry(surface, closed):
    """Bound all native indices even for a directly constructed Surface."""
    if not isinstance(surface, Surface):
        raise TypeError("expected a fixed Surface")
    points, faces, labels = surface.points, surface.triangles, surface.mapping
    if not all(
        isinstance(a, np.ndarray) and a.ndim == 2 and a.shape[1] == 3
        for a in (points, faces, labels)
    ):
        raise ValueError("expected three columns for vertices, triangles and edge labels")
    if points.dtype != np.float64 or faces.dtype != np.int64 or labels.dtype != np.int32:
        raise ValueError("expected float64 vertices, int64 faces and int32 edge labels")
    if faces.shape != labels.shape or not 1 <= len(faces) < 2**30:
        raise ValueError("expected one label row per triangle")
    if faces.min() < 0 or faces.max() >= len(points):
        raise ValueError("invalid vertex index")
    # ctypes releases the GIL. Keep a private copy of the indices we
    # check so a caller cannot mutate them while C++ writes to the matrix.
    labels = np.array(labels, copy=True, order="C")
    limit = 3 * len(faces) // 2
    # Check signed limits before abs() to avoid INT_MIN overflow.
    if labels.min() < -limit or labels.max() > limit or (closed and (labels == 0).any()):
        raise ValueError("invalid edge label")
    n = int(np.abs(labels).max())
    if not n:
        raise ValueError("at least one shared edge is required")
    if not np.isfinite(points).all():
        raise ValueError("expected finite vertices")
    xyz = np.ascontiguousarray(points[faces])
    area = np.linalg.norm(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), axis=1)
    if not (np.isfinite(area) & (area > 0)).all():
        raise ValueError("expected finite nondegenerate triangles")
    return xyz, labels, n


def self_matrix(
    surface: Surface,
    k,
    *,
    epsilon=1.0,
    dielectric=False,
    derivative=False,
    order=12,
    degree=6,
    cutoff=2.0,
):
    """Return the PEC matrix or one side of the PMCHWT transmission matrix.

    Electric and normalized magnetic edge currents are stacked as J, M/ETA.
    The blocks are [L, K] and [-K, N]. Reciprocity is a transpose without
    conjugation within each block. No half-jump terms are included, since
    these cancel between the two sides of a transmission boundary.
    """
    return _assemble(
        surface,
        k,
        epsilon=epsilon,
        dielectric=dielectric,
        derivative=derivative,
        order=order,
        degree=degree,
        cutoff=cutoff,
    )[0]


def _assemble(
    surface, k, *, epsilon, dielectric, derivative, order, degree=6, cutoff=2.0, loops=False
):
    """Assemble one medium, optionally recording its static vertex-curl moments."""
    if (
        any(
            not isinstance(x, Real) or isinstance(x, bool) or not np.isfinite(x)
            for x in (k, cutoff)
        )
        or k <= 0
        or cutoff < 1
    ):
        raise ValueError("expected a positive free-space wavenumber and cutoff at least one")
    if not isinstance(derivative, bool) or not isinstance(dielectric, bool):
        raise TypeError("derivative and dielectric must be booleans")
    if getattr(epsilon, "requires_grad", False):
        raise ValueError("use gradients.dielectric for a live permittivity")
    eps = complex(epsilon)
    if not np.isfinite(eps) or eps.real <= 0 or eps.imag > 0:
        raise ValueError("expected a passive dielectric with positive real permittivity")
    if not dielectric and (derivative or eps != 1):
        raise ValueError("material parameters require a dielectric boundary")
    xyz, labels, n = _geometry(surface, dielectric)
    rule, outer = smooth_rule(degree), _outer(order)
    if loops:
        if not dielectric or derivative or len(surface.points) > len(xyz) + 2:
            raise ValueError("static loop moments require a closed dielectric surface")
        vertices = len(surface.points)
        faces = np.array(surface.triangles, dtype=np.int32, order="C", copy=True)
    else:
        vertices = 0
        faces = np.empty((0, 3), dtype=np.int32)
    static = np.zeros((vertices, vertices))
    size = 2 * n if dielectric else n
    out = np.zeros((size, size), dtype=np.complex128)
    status = _kernel()(
        len(xyz),
        xyz,
        n,
        labels,
        k,
        eps.real,
        eps.imag,
        cutoff,
        len(outer),
        outer,
        len(rule),
        rule,
        derivative,
        dielectric,
        out,
        vertices,
        faces,
        static,
    )
    if status == 1:
        raise MemoryError("triangle quadrature allocation failed")
    if status:
        raise RuntimeError("triangle assembly failed")
    out *= ETA / (4 * pi)
    if loops:
        static *= ETA / (4 * pi)
    if not np.isfinite(out).all() or not np.isfinite(static).all():
        raise ArithmeticError("nonfinite surface interaction")
    return out, static
