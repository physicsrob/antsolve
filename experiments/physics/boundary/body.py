"""Tangential PMCHWT for one penetrable object, with e^(+j omega t)."""

from ctypes import CDLL, c_double, c_int
from functools import cache, cached_property
from math import pi, sqrt
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy import linalg, sparse, spatial

from ...bends import rwg

ETA = rwg.ETA


def _permittivity(value):
    eps = complex(value)
    if not np.isfinite(eps) or eps.real <= 0 or eps.imag > 0:
        raise ValueError("this experiment requires a passive dielectric")
    return eps


@cache
def _kernel():
    with tempfile.TemporaryDirectory(prefix="dielectric-") as path:
        lib = Path(path) / "scattering.so"
        subprocess.run(
            [
                os.environ.get("CXX", "g++"),
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-O3",
                "-fno-math-errno",
                str(Path(__file__).with_name("kernel.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        handle = CDLL(str(lib))
    f = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    c = np.ctypeslib.ndpointer(dtype=np.complex128, flags="C_CONTIGUOUS")
    # Both entry points take the mesh, air k, complex eps, cutoff, and a rule.
    common = [c_int, f, c_int, i, c_double, c_double, c_double, c_double, c_int, f]
    handle.dielectric.argtypes = [*common, c_int, f, c_int, c_int, c]
    handle.dielectric.restype = None
    handle.fields.argtypes = [*common, c, c_int, f, c]
    handle.fields.restype = c_int
    return handle


def cube(
    center, side, divisions, k, *, checker=True, grading=0.0, rings=0, corner=0, width=1, **kw
):
    """12 n² panels, optionally refining one face or grading all edges.

    With even n the four center cells on the +x face can have square rings
    for measurements very close to that spot. Alternatively, corner adds
    nested square grids of width cells per side at the positive corner,
    on all three adjacent faces. Grading clusters nodes at edges.
    """
    n = divisions
    if side <= 0 or n < 1 or not 0 <= grading <= 1:
        raise ValueError("invalid cube geometry")
    if rings < 0 or (rings and n % 2):
        raise ValueError("square ring refinement requires an even division count")
    if corner < 0 or (corner and (rings or grading or not 1 <= width <= n)):
        raise ValueError("choose either face or corner refinement")
    t = np.linspace(-0.5, 0.5, n + 1)
    t = side * ((1 - grading) * t + grading * 0.5 * np.sin(np.pi * t))
    corners = {}
    triangles = []

    def point(p):
        return corners.setdefault(tuple(p), len(corners))

    for axis in range(3):
        for high in (0, n):
            for i in range(n):
                for j in range(n):
                    if (
                        rings
                        and axis == 0
                        and high
                        and i in (n // 2 - 1, n // 2)
                        and j in (n // 2 - 1, n // 2)
                    ):
                        continue
                    if corner and high and i >= n - width and j >= n - width:
                        continue
                    outline = []
                    for row, col in [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]:
                        p = np.roll([t[high], t[row], t[col]], axis)
                        outline.append(point(p))
                    if not high:
                        outline[1], outline[3] = outline[3], outline[1]
                    if checker and (i + j) % 2:
                        outline = outline[1:] + outline[:1]
                    a, b, c, d = outline
                    triangles.extend(((a, b, c), (a, c, d)))
    if corner:
        # Densify all three faces at the positive corner. Use a dyadic lattice
        # to match shared vertices and retain the original coarse boundary.
        uv = np.indices((width + 1, width + 1)).reshape(2, -1).T
        grid = np.unique(np.concatenate([uv * 2**r for r in range(corner + 1)]), axis=0)
        tris = spatial.Delaunay(grid).simplices

        def coordinate(index):
            loc, fraction = divmod(index, 2**corner)
            if fraction == 0:
                return t[n - loc]
            return t[n] - (side / n) * index / 2**corner

        for axis in range(3):
            labels = np.array(
                [point(np.roll([t[n], coordinate(u), coordinate(v)], axis)) for u, v in grid]
            )
            triangles.extend(labels[tris])
    if rings:
        # Preserve mirror symmetries of the face and match all edge vertices.
        t0 = t[n // 2 + 1]
        offsets = np.array([(-1, -1), (0, -1), (1, -1), (1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0)])
        outer = [point([t[n], t[n // 2 + y], t[n // 2 + z]]) for y, z in offsets]
        for _ in range(rings):
            t0 *= 0.5
            inner = [point([t[n], t0 * y, t0 * z]) for y, z in offsets]
            for r in range(8):
                a, b = outer[r - 1], outer[r]
                c, d = inner[r], inner[r - 1]
                if r % 2:
                    triangles.extend(((a, b, c), (a, c, d)))
                else:
                    triangles.extend(((a, b, d), (b, c, d)))
            outer = inner
        mid = point([t[n], 0.0, 0.0])
        triangles.extend((outer[r - 1], outer[r], mid) for r in range(8))
    return Body(np.array(list(corners)) + center, triangles, k, **kw)


def sphere(center, radius, level, k, *, match_volume=False, **kw):
    """20 n² inscribed triangles from projecting the subdivided icosahedron."""
    n = level
    if radius <= 0 or n < 1:
        raise ValueError("invalid sphere geometry")
    vertices = np.array(
        [
            np.roll([0, i, j * (1 + sqrt(5)) / 2], a)
            for a in range(3)
            for i in (-1, 1)
            for j in (-1, 1)
        ]
    )
    weights = np.array([(i, j, n - i - j) for i in range(n + 1) for j in range(n - i + 1)])
    nodes = (weights @ vertices[spatial.ConvexHull(vertices).simplices]).reshape(-1, 3)
    _, unique = np.unique(nodes.round(12), axis=0, return_index=True)
    p = nodes[unique]
    p *= radius / np.linalg.norm(p, axis=1, keepdims=True)
    hull = spatial.ConvexHull(p)
    if match_volume:
        p *= (4 * pi * radius**3 / (3 * hull.volume)) ** (1 / 3)
    triangles = hull.simplices.copy()
    a, b, c = np.moveaxis(p[triangles], 1, 0)
    reverse = np.sum(a * np.cross(b - a, c - a), axis=1) < 0
    triangles[reverse] = triangles[reverse, ::-1]
    return Body(p + center, triangles, k, **kw)


class Body:
    """Fixed geometry. Reuse the exterior operator and the last factorization."""

    def __init__(self, points, faces, k, *, order=10, degree=5, cutoff=1.65, both=False):
        if not np.isfinite([k, cutoff]).all() or k <= 0 or cutoff < 1 or order < 4:
            raise ValueError("invalid operator settings")
        points = np.asarray(points, dtype=float)
        faces = np.asarray(faces)
        if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
            raise ValueError("expected finite Cartesian points")
        if (
            faces.ndim != 2
            or faces.shape[1] != 3
            or not len(faces)
            or not np.issubdtype(faces.dtype, np.integer)
            or faces.min() < 0
            or faces.max() >= len(points)
        ):
            raise ValueError("expected triangles with valid point indices")
        faces = faces.astype(np.int64, copy=False)
        self.mapping, incidence = rwg.edges(faces)
        if np.any(self.mapping == 0):
            raise ValueError("a dielectric requires a closed surface")
        self.xyz = np.ascontiguousarray(points[faces])
        a, b, c = np.moveaxis(self.xyz, 1, 0)
        area = np.cross(b - a, c - a) / 2
        self.volume = np.sum((a - a[0]) * area) / 3
        if self.volume <= 0 or (np.linalg.norm(area, axis=1) == 0).any():
            raise ValueError("inverted or degenerate mesh")
        self.k = float(k)
        self._rule = np.ascontiguousarray(rwg._smooth(degree))
        self._outer = np.ascontiguousarray(rwg._rule(order))
        self._cutoff, self._both = cutoff, both
        self.n = incidence.shape[1]
        self._factor, self._eps = None, None
        # Integrate fields in SI units with RWGs carrying one ampere per edge.
        q = self._rule
        x = q[:, :3] @ self.xyz
        self.points = x.reshape(-1, 3)
        vectors = (x[:, :, :, None] - self.xyz.transpose(0, 2, 1)[:, None]) / 2
        weights = (vectors * q[None, :, 3, None, None]).reshape(-1, 3)
        rows = np.repeat(np.arange(weights.shape[0]), 3)
        key = np.repeat(self.mapping, 3 * len(q), axis=0).ravel()
        self._test = sparse.coo_matrix(
            (weights.ravel() * np.sign(key), (np.abs(key) - 1, rows)),
            shape=(self.n, weights.size // 3),
        ).tocsr()

    def test(self, electric, magnetic):
        """Test incident fields in V/m and A/m sampled on body.points.

        Fields must have shape (num_points,3) or (num_points,3,num_drives).
        """
        e, h = np.asarray(electric), np.asarray(magnetic)
        if e.shape != h.shape or e.shape[:2] != self.points.shape or e.ndim not in (2, 3):
            raise ValueError("one vector per sample and incident field required")
        return np.concatenate(
            (
                self._test @ e.reshape(-1, *e.shape[2:]),
                ETA * (self._test @ h.reshape(-1, *h.shape[2:])),
            )
        )

    def medium(self, epsilon, *, derivative=False):
        """One side of the weak transmission operator or its material slope."""
        eps = _permittivity(epsilon)
        d = np.zeros((2 * self.n, 2 * self.n), dtype=complex)
        _kernel().dielectric(
            len(self.xyz),
            self.xyz,
            self.n,
            self.mapping,
            self.k,
            eps.real,
            eps.imag,
            self._cutoff,
            len(self._outer),
            self._outer,
            len(self._rule),
            self._rule,
            derivative,
            self._both,
            d,
        )
        d *= ETA / (4 * pi)
        return d

    @cached_property
    def exterior(self):
        return self.medium(1)

    def matrix(self, epsilon):
        """Raw PMCHWT matrix for edge flux coefficients of [J, M/eta_air]."""
        if epsilon == 1:
            return 2 * self.exterior
        d = self.medium(epsilon)
        d += self.exterior
        return d

    def solve(self, epsilon, rhs):
        """Solve for total boundary currents for one or many incident fields."""
        epsilon = _permittivity(epsilon)
        if self._eps != epsilon:
            self._factor = self._eps = None
            d = self.matrix(epsilon)
            self._factor = linalg.lu_factor(d.T, overwrite_a=True)
            self._eps = epsilon
        return linalg.lu_solve(self._factor, rhs, trans=1)

    def derivative(self, epsilon, rhs):
        """Material derivative for fixed geometry and incident fields."""
        q = self.solve(epsilon, rhs)
        return -self.solve(epsilon, self.medium(epsilon, derivative=True) @ q)

    def reaction(self, rhs, q):
        """Added impedance for exterior electric current sources, no conjugation."""
        n = self.n
        return -rhs[:n].T @ q[:n] + rhs[n:].T @ q[n:]

    def moments(self, q):
        """J dS and M dS / eta_air, each sampled on body.points."""
        shape = (len(self.points), 3, *q.shape[1:])
        return (
            (self._test.T @ q[: self.n]).reshape(shape),
            (self._test.T @ q[self.n :]).reshape(shape),
        )

    def far(self, q, directions):
        """Exterior r exp(+jkr) E for a single solution and Cartesian unit vectors."""
        j, m = self.moments(q)
        if j.ndim != 2:
            raise ValueError("far field requires a single drive")
        directions = np.asarray(directions)
        if (
            directions.ndim != 2
            or directions.shape[1] != 3
            or not np.allclose(np.linalg.norm(directions, axis=1), 1)
        ):
            raise ValueError("expected Cartesian unit directions of shape (n,3)")
        out = np.empty(directions.shape, dtype=complex)
        for start in range(0, len(directions), 32):
            r = directions[start : start + 32]
            phase = np.exp(1j * self.k * (r @ self.points.T))
            v = phase @ j
            out[start : start + 32] = (
                v - r * np.sum(v * r, axis=1)[:, None] - np.cross(r, phase @ m)
            )
        return -1j * self.k * ETA / (4 * pi) * out

    def fields(self, q, xyz, *, interior=None):
        """Scattered E and H outside, or total fields inside if interior=epsilon_r.

        Direct integration of the electric dyad. Keep evaluation points clear
        of the boundary and refine the sampling before using close results.
        """
        if q.ndim != 1:
            raise ValueError("near fields require a single drive")
        j, m = self.moments(q)
        eps = 1 if interior is None else _permittivity(interior)
        if interior is not None:
            j, m = -j, -m
        k = self.k * np.sqrt(complex(eps))
        xyz = np.asarray(xyz)
        electric, magnetic = [np.empty(xyz.shape, dtype=complex) for _ in range(2)]
        step = max(1, 65536 // len(j))
        for first in range(0, len(xyz), step):
            sl = slice(first, first + step)
            displacement = xyz[sl, None, :] - self.points
            r = np.linalg.norm(displacement, axis=2)
            if np.any(r == 0):
                raise ValueError("singular observation on boundary")
            u = displacement / r[:, :, None]
            g = np.exp(-1j * k * r) / (4 * pi * r)
            grad = g * (-1j * k - 1 / r)
            d = (1j + 1 / (k * r)) / (k * r)

            def dyad(source):
                axial = np.sum(u * source, axis=2)
                return (g * (1 - d)) @ source + np.einsum("ij,ijk->ik", g * (3 * d - 1) * axial, u)

            def curl(source):
                return np.einsum("ij,ijk->ik", grad, np.cross(u, source))

            electric[sl] = ETA * (-1j * self.k * dyad(j) - curl(m))
            magnetic[sl] = curl(j) - 1j * self.k * eps * dyad(m)
        return electric, magnetic

    def potentials(self, q, xyz, *, interior=None, degree=6, cutoff=3.0):
        """Same convention as fields, using potentials for points near the surface.

        Uses the analytic source moments, a single gradient and the RWG divergence.
        Callers must specify the correct medium and avoid points on the interface.
        """
        q = np.ascontiguousarray(q, dtype=complex)
        xyz = np.ascontiguousarray(xyz, dtype=float)
        if q.shape != (2 * self.n,) or xyz.ndim != 2 or xyz.shape[1] != 3:
            raise ValueError("expected one solved drive and coordinates of shape (n,3)")
        if cutoff < 1:
            raise ValueError("invalid integration cutoff")
        eps = 1 if interior is None else _permittivity(interior)
        rule = np.ascontiguousarray(rwg._smooth(degree))
        out = np.empty((len(xyz), 2, 3), dtype=complex)
        on_surface = _kernel().fields(
            len(self.xyz),
            self.xyz,
            self.n,
            self.mapping,
            self.k,
            eps.real,
            eps.imag,
            cutoff,
            len(rule),
            rule,
            q if interior is None else -q,
            len(xyz),
            xyz,
            out,
        )
        if on_surface:
            raise ValueError("observation on the interface")
        out *= 1 / (4 * pi)
        return ETA * out[:, 0], out[:, 1]
