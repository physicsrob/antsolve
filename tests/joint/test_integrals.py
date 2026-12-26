"""Independent tests for scalar, vector and curl interactions on triangles."""

from dataclasses import replace
from math import factorial, pi
import unittest
from unittest.mock import patch

import numpy as np

from antsolve.solvers.joint.coupling import mutual
from antsolve.solvers.joint.integrals import _outer, self_matrix, smooth_rule
from antsolve.solvers.joint.mesh import surface
from antsolve.solvers.joint.metal import sheet
from antsolve.solvers.joint.solid import sphere
from antsolve.solvers.joint.types import ETA
from .fixtures import tetrahedron, tile


EPS = 2 - 0.2j
K = 0.7


def _asymmetric():
    return replace(
        tetrahedron(),
        points=np.array(
            [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.2, 0.85, 0.08],
                [0.38, 0.23, 0.83],
            ]
        ),
    )


def _hinge(p, q, a, b, n):
    """Integrate a bare four-dimensional panel pair by a Duffy transform.

    Let each point interpolate between the common edge and its opposite
    vertex. Split the cube of the two heights and absolute edge-coordinate
    difference according to the largest of the three. Its Jacobian supplies
    the two powers of distance needed by the curl. No analytic subtraction.
    """
    start, end = [x for x in p if np.any((x == q).all(axis=1))]
    (tip_p,) = [x for x in p if not np.any((x == q).all(axis=1))]
    (tip_q,) = [x for x in q if not np.any((x == p).all(axis=1))]
    grid, weights = np.polynomial.legendre.leggauss(n)
    indices = np.indices((n,) * 4).reshape(4, -1)
    w = np.prod(weights[indices], axis=0) / 16
    r, u, v, t = 0.5 * (1 + grid[indices])
    electric, curl = 0j, 0j
    for h, j, d in ((r, r * u, r * v), (r * u, r, r * v), (r * u, r * v, r)):
        low = t * (1 - d)
        for s1, s2 in ((low, low + d), (low + d, low)):
            x = start + np.outer(h, tip_p - start) + np.outer((1 - h) * s1, end - start)
            y = start + np.outer(j, tip_q - start) + np.outer((1 - j) * s2, end - start)
            distance = np.linalg.norm(x - y, axis=1)
            z = -1j * K * np.sqrt(EPS) * distance
            g = 4 * (1 - h) * (1 - j) * (1 - d) * r**2 * w * np.exp(z) / distance
            test, source = (x - a) / 2, (y - b) / 2
            electric += 1j * K * (g @ ((test * source).sum(axis=1) - 1 / (EPS * K * K)))
            curl += (g * (z - 1) / distance**2) @ (test * np.cross(x - y, source)).sum(axis=1)
    return ETA / (4 * pi) * np.array([electric, curl])


def _opposite_edges(m, order):
    """Every supporting panel of edge 1 shares an edge with both panels of edge 6."""
    out = np.zeros(2, dtype=complex)
    for i, a in zip(*np.nonzero(abs(m.mapping) == 1)):
        for j, b in zip(*np.nonzero(abs(m.mapping) == 6)):
            sign = np.sign(m.mapping[i, a] * m.mapping[j, b])
            out += sign * _hinge(m.xyz[i], m.xyz[j], m.xyz[i, a], m.xyz[j, b], order)
    return out


def _combine(first, second):
    """Assemble two disjoint test meshes through the same-body kernel."""
    return replace(
        first,
        points=np.vstack([first.points, second.points]),
        triangles=np.vstack([first.triangles, second.triangles + len(first.points)]),
        mapping=np.vstack([first.mapping, second.mapping + first.n * np.sign(second.mapping)]),
    )


def _subdivide(m):
    """Restrict each parent field to four child triangles without changing it."""
    points, triangles, mids = m.points.tolist(), [], {}

    def midpoint(a, b):
        pair = tuple(sorted((a, b)))
        if pair not in mids:
            mids[pair] = len(points)
            points.append(((m.points[a] + m.points[b]) / 2).tolist())
        return mids[pair]

    for a, b, c in m.triangles:
        ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
        triangles.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
    child = surface(points, triangles, closed=True)
    lift = np.zeros((child.n, m.n))
    for k, labels in enumerate(m.mapping):
        tri = m.xyz[k]
        normal = np.cross(tri[1] - tri[0], tri[2] - tri[0])
        for f in range(4 * k, 4 * k + 4):
            for a, edge in enumerate(child.mapping[f]):
                if edge < 0:
                    continue
                b, c = child.xyz[f, [a - 2, a - 1]]
                # Flux through the new edge is exactly the midpoint value
                # times its signed co-normal. normal has length 2*area.
                flux = ((b + c) / 2 - tri) @ np.cross(c - b, normal) / (normal @ normal)
                lift[edge - 1, abs(labels) - 1] = np.sign(labels) * flux
    return child, np.kron(np.eye(2), lift)


class TriangleIntegrals(unittest.TestCase):
    def test_equal_sides_under_rigid_motion_and_cyclic_renumbering(self):
        axis = np.array([1.0, 2.0, -2.0]) / 3
        rotation = 2 * np.outer(axis, axis) - np.eye(3)
        plate = sheet((0.19, 0.03, 0.0), 0.23, 2)
        ball = sphere((0.068, 0.011, 0.103), 0.036, 1, match_volume=True)
        for m, options in [
            (plate, {}),
            (ball, dict(dielectric=True, epsilon=EPS)),
            (ball, dict(dielectric=True, epsilon=EPS, derivative=True)),
        ]:
            with self.subTest(**options):
                expected = self_matrix(m, 2 * pi, order=8, **options)
                moved = replace(m, points=m.points @ rotation.T + [0.11, -0.07, 0.15])
                cycled = replace(
                    m,
                    triangles=np.roll(m.triangles, 1, axis=1),
                    mapping=np.roll(m.mapping, 1, axis=1),
                )
                for mesh in (moved, cycled):
                    actual = self_matrix(mesh, 2 * pi, order=8, **options)
                    self.assertLess(abs(actual - expected).max(), 1e-11 * abs(expected).max())

    def test_cubature_moments(self):
        for degree in (5, 6):
            for q in (smooth_rule(degree), _outer(12)):
                for a in range(degree + 1):
                    for b in range(degree + 1 - a):
                        c = degree - a - b
                        value = q[:, 3] @ (q[:, :3] ** [a, b, c]).prod(axis=1)
                        exact = (
                            2 * factorial(a) * factorial(b) * factorial(c) / factorial(degree + 2)
                        )
                        self.assertAlmostEqual(value, exact, delta=5e-15)

    def test_direct_hinge_curl_and_electric(self):
        m = _asymmetric()
        ref = _opposite_edges(m, 10)
        np.testing.assert_allclose(_opposite_edges(m, 8), ref, rtol=1e-8)
        for order, limit in ((12, 1e-6), (24, 2e-8)):
            z = self_matrix(m, K, epsilon=EPS, dielectric=True, order=order)
            np.testing.assert_allclose(z[0, [5, 11]], ref, rtol=limit)

    def test_coincident_and_adjacent_panels_on_subdivision(self):
        m = _asymmetric()
        child, lift = _subdivide(m)
        for order, limit in ((12, 5e-6), (24, 5e-7)):
            a = self_matrix(m, K, epsilon=EPS, dielectric=True, order=order)
            b = self_matrix(child, K, epsilon=EPS, dielectric=True, order=order)
            self.assertLess(abs(lift.T @ b @ lift - a).max(), limit * abs(a).max())

    def test_transmission_blocks_and_analytic_derivative(self):
        m = _asymmetric()

        def matrix(eps):
            return self_matrix(m, K, epsilon=eps, dielectric=True)

        n = m.n
        np.testing.assert_allclose(matrix(1)[:n, :n], self_matrix(m, K), rtol=1e-13)
        z = matrix(EPS)
        np.testing.assert_allclose(z[n:, n:], EPS * z[:n, :n], rtol=1e-13)
        np.testing.assert_allclose(z[:n, n:], -z[n:, :n].T, atol=1e-14)
        slope = self_matrix(m, K, epsilon=EPS, dielectric=True, derivative=True)
        for step in (1e-4, 1e-4j):
            fd = (matrix(EPS + step) - matrix(EPS - step)) / (2 * step)
            self.assertLess(abs(fd - slope).max(), 5e-9 * abs(slope).max())

    def test_mixed_blocks_for_unequal_panels(self):
        # Exercise both orientations of the size-dependent singular subtraction
        # and the distant cubature rule. The independent mutual kernel bisects
        # the larger panel. Its lower half must recover the -K reaction.
        base = _asymmetric()
        for sx, sy, z in (
            (0.025, 0.1, 0.13),
            (0.025, 0.1, 0.5),
            (0.1, 0.025, 0.055),
            (0.1, 0.025, 0.13),
            (0.1, 0.025, 0.5),
        ):
            t = replace(base, points=sx * base.points)
            s = replace(base, points=sy * base.points)
            shift = np.array([0.1 * z, -0.1 * z, z])
            pair = _combine(replace(t, points=t.points + shift), s)
            a = self_matrix(pair, K, dielectric=True, order=20)
            b = mutual(t, s, K, shift, dielectric=True, order=9)
            for i in (0, 1):
                block = a[i * pair.n : i * pair.n + t.n, t.n : pair.n]
                ref = b[i * t.n : (i + 1) * t.n]
                self.assertLess(abs(block - ref).max(), 1e-5 * abs(ref).max())

    def test_close_panels_use_stable_gradient_remainder(self):
        # Combine two mirrored test meshes solely to probe the integrator.
        # Matching quadrature points on aligned panels have R = gap. Direct
        # subtraction at gap 1e-10 produced a K term above 3000 ohms.
        m = tetrahedron()

        def crossing(gap):
            reflected = m.points * [1, 1, -1] - [0, 0, gap]
            pair = _combine(m, replace(m, points=reflected))
            z = self_matrix(pair, K, epsilon=EPS, dielectric=True, order=16)
            return z[0, pair.n + m.n + 1]

        reference = crossing(1e-8)
        self.assertGreater(abs(reference), 1)
        self.assertLess(abs(crossing(1e-10) - reference), 1e-6)
        self.assertLess(abs(crossing(1e-12) - reference), 1e-6)

    def test_free_edges_and_similarity(self):
        m = tile()
        z = self_matrix(m, K)
        self.assertEqual(z.shape, (1, 1))
        self.assertGreater(z[0, 0].real, 0)
        moved = replace(m, points=0.25 * m.points + [0.7, 0.3, -0.2])
        np.testing.assert_allclose(self_matrix(moved, 4 * K), z, rtol=1e-12)

    @patch("antsolve.solvers.joint._kernels.triangles.assemble")
    def test_reject_before_numba_call(self, assemble):
        m = tile()
        bad = np.iinfo(np.int32).min
        for invalid in (
            replace(m, points=m.points.astype(np.float32)),
            replace(m, triangles=m.triangles - 1),
            replace(m, mapping=m.mapping[:1]),
            replace(m, mapping=np.full_like(m.mapping, bad)),
            replace(m, points=np.zeros_like(m.points)),
        ):
            with self.assertRaises(ValueError):
                self_matrix(invalid, K)
        for options in (
            dict(order=3),
            dict(order=12.5),
            dict(degree=4),
            dict(cutoff=np.nan),
            dict(derivative=True),
            dict(dielectric=True),
            dict(epsilon=2 + 0.1j),
            dict(epsilon=1.5),
        ):
            with self.assertRaises(ValueError):
                self_matrix(m, K, **options)
        assemble.assert_not_called()
