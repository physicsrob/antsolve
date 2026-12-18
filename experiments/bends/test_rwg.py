"""Independent integration and conservation checks on the triangular sheets."""

from importlib.util import find_spec
from math import factorial, pi
import unittest

import numpy as np

from experiments.bends import facets

if find_spec("scipy"):
    from experiments.bends import rwg


ETA = 376.73
K = 6.283185308 * 299792458 / 299.8e6


def _gauss(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def _triangle(p, n):
    """Cartesian nodes and normalized areas using an ungraded tensor rule."""
    x, w = _gauss(n)
    u, v = np.meshgrid(x, x, indexing="ij")
    bary = np.stack((u, (1 - u) * v, (1 - u) * (1 - v)), axis=2)
    return bary.reshape(-1, 3) @ p, (2 * (1 - u) * np.outer(w, w)).ravel()


def _separated(a, b):
    """Direct four-dimensional quadrature without a singularity subtraction."""
    x, wx = _triangle(a, 15)
    y, wy = _triangle(b, 15)
    r = np.linalg.norm(x[:, None] - y, axis=-1)
    g = np.outer(wx, wy) * np.exp(-1j * K * r) / r
    return np.array([[np.sum(g * (K**2 / 4 * ((x - i) @ (y - j).T) - 1)) for j in b] for i in a])


def _self(p, n=24):
    """Split the difference of two barycentric points into six sign sectors.

    In a sector with one positive component, X=rho*v_i+(1-rho)*W and
    Y=rho*V(t)+(1-rho)*W. V runs along the opposite edge and W is uniform
    in the triangle. The normalized measure is 2*rho*(1-rho)^2 d rho dt
    times the normalized W measure. rho cancels the Green singularity.
    """
    u, w = _gauss(n)
    rho = u[:, None]
    center = p.mean(0)
    variance = np.sum((p - center) ** 2) / 12
    result = np.zeros((3, 3), complex)
    for i in range(3):
        a, b, c = np.roll(p, -i, axis=0)
        edge = c - b
        length = np.linalg.norm(edge)
        foot = (a - b) @ edge / length**2
        h = np.linalg.norm(a - b - foot * edge)
        # dt / |v_i-V(t)| = dz / length, even for long narrow triangles.
        lo, hi = np.arcsinh((np.array([0.0, 1.0]) - foot) * length / h)
        z = lo + (hi - lo) * u
        t = foot + h * np.sinh(z) / length
        distance = rho * (h * np.cosh(z))
        x = center + rho[..., None] * (a - center)
        y = center + rho[..., None] * (b + t[:, None] * edge - center)
        g = 2 * (1 - rho) ** 2 * np.exp(-1j * K * distance) * np.outer(w, w) * (hi - lo) / length
        for j, v in enumerate(p):
            for k, f in enumerate(p):
                dot = ((x - v) * (y - f)).sum(axis=-1) + (1 - rho) ** 2 * variance
                result[j, k] += np.sum(g * (K**2 / 4 * dot - 1))
    return result + result.T


def _pair(*p, order=12, degree=5):
    """Independent positive orientation on each of the six local functions."""
    n = 3 * len(p)
    identity = np.arange(1, n + 1, dtype=np.int32)
    raw = rwg._assemble(np.ascontiguousarray(p), identity, n, K, order, degree, 2.0, 1)
    return (raw + raw.T)[:3, -3:] / (1j * ETA / (4 * pi * K))


def _joined(p, q, n):
    """Direct Duffy rule on two triangles with the same first two vertices."""
    t, w = _gauss(n)
    rho, u, v, s = np.indices((n,) * 4).reshape(4, -1)
    weights = w[rho] * w[u] * w[v] * w[s]
    rho, u, v, s = t[rho], t[u], t[v], t[s]
    base, edge = p[0], p[1] - p[0]
    value = np.zeros((3, 3), complex)
    # Split according to which point projects farther along the edge,
    # then scale the two heights and edge-coordinate difference by their max.
    for a, b, d in ((rho, rho * u, rho * v), (rho * u, rho, rho * v), (rho * u, rho * v, rho)):
        t0 = s * (1 - d)
        for i, j in ((t0, t0 + d), (t0 + d, t0)):
            x = (1 - a[:, None]) * (base + i[:, None] * edge) + a[:, None] * p[2]
            y = (1 - b[:, None]) * (base + j[:, None] * edge) + b[:, None] * q[2]
            r = np.linalg.norm(x - y, axis=-1)
            g = 4 * (1 - a) * (1 - b) * (1 - d) * weights * rho**2 * np.exp(-1j * K * r) / r
            value += (
                K**2
                / 4
                * np.einsum("n,nic,njc->ij", g, x[:, None] - p, y[:, None] - q, optimize=True)
                - g.sum()
            )
    return value


@unittest.skipUnless(find_spec("scipy"), "surface solver needs SciPy")
class TriangleTests(unittest.TestCase):
    def test_cubature(self):
        for degree in (5, 6):
            for quad in (rwg._smooth(degree), rwg._rule(12)):
                for a in range(degree + 1):
                    for b in range(degree + 1 - a):
                        c = degree - a - b
                        actual = quad[:, 3] @ (quad[:, :3] ** [a, b, c]).prod(axis=1)
                        expected = (
                            2 * factorial(a) * factorial(b) * factorial(c) / factorial(degree + 2)
                        )
                        self.assertAlmostEqual(actual, expected, delta=4e-15)

    def check_block(self, actual, expected, tol):
        self.assertLess(abs(actual - expected).max(), tol * abs(expected).max())
        # Equal and opposite coefficients annihilate the large scalar term.
        a = actual[1:] - actual[0]
        e = expected[1:] - expected[0]
        self.assertLess(abs(a - e).max(), tol * abs(e).max())

    def test_separated(self):
        a = np.array([[0.0, 0.0, 0.002], [0.035, 0.02, 0.007], [0.004, 0.042, 0.008]])
        b = np.array([[0.005, 0.012, 0.032], [-0.002, 0.015, 0.041], [0.032, -0.003, 0.049]])
        small = b / 3 + [0.005, 0, 0.015]
        for p, q in ((a, b), (a, b + [0, 0, 0.25]), (a, small), (small, a)):
            ref = _separated(p, q)
            self.check_block(_pair(p, q), ref, 1e-8)
            self.check_block(_pair(p, q, order=20, degree=6), ref, 2e-11)

    def test_self(self):
        for mesh in (facets.fan(), facets.bend()):
            tri = mesh.points[mesh.triangles]
            lengths = np.linalg.norm(tri - np.roll(tri, 1, axis=1), axis=-1)
            area2 = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
            aspect = lengths.max(axis=1) ** 2 / area2
            for i in (aspect.argmin(), aspect.argmax()):
                ref = _self(tri[i], 32)
                self.check_block(_self(tri[i]), ref, 2e-9)
                self.check_block(_pair(tri[i]), ref, 1.5e-5)
                self.check_block(_pair(tri[i], order=24, degree=6), ref, 3e-8)

    def test_hinged(self):
        p = np.array([[0.0, 0.0, 0.0], [0.03, 0.0, 0.0], [0.008, 0.024, 0.0]])
        q = np.array([*p[:2], [0.012, 0.012, 0.024]])
        ref = _joined(p, q, 14)
        self.check_block(_joined(p, q, 10), ref, 1e-10)
        self.check_block(_pair(p, q), ref, 1e-7)
        self.check_block(_pair(p, q, order=24, degree=6), ref, 5e-10)

    def test_unsolved_fan(self):
        """Use arbitrary currents to test the equation independently of a solve."""
        mesh = facets.fan(around=4)
        tri = mesh.points[mesh.triangles]
        k, inc, z, rhs = rwg.equation(mesh, degree=6)
        self.assertAlmostEqual(k, K, delta=2e-15)
        rng = np.random.default_rng(1982)
        c = rng.normal(size=len(rhs)) + 1j * rng.normal(size=len(rhs))
        outgoing = (inc @ c).reshape(-1, 3)
        nodes, w = _triangle(tri, 6)
        moments = 0.5 * np.einsum("tf,tqfc->tqc", outgoing, nodes[:, :, None] - tri[:, None])
        moments *= w[None, :, None]
        work = np.einsum("tqc,tc->", moments.conj(), mesh.drive)
        self.assertAlmostEqual(work, np.vdot(c, rhs), delta=2e-14)
        source = moments.reshape(-1, 3)
        divergence = (outgoing.sum(axis=1)[:, None] * w).ravel()
        # Integration by parts checks edge signs, including the two three-way
        # seams. No current leaves the open rims and no line charge remains.
        mu, wm = np.polynomial.legendre.leggauss(12)
        phi = np.arange(24) * pi / 12
        st = np.sqrt(1 - mu**2)
        ray = np.column_stack(
            (
                np.outer(st, np.cos(phi)).ravel(),
                np.outer(st, np.sin(phi)).ravel(),
                np.repeat(mu, len(phi)),
            )
        )
        phase = np.exp(1j * k * (ray @ nodes.reshape(-1, 3).T))
        f = phase @ source
        np.testing.assert_allclose(
            phase @ divergence, -1j * k * (f * ray).sum(axis=-1), rtol=0, atol=1e-12
        )
        x, weighted = rwg.elements(mesh, outgoing)
        np.testing.assert_allclose(
            np.exp(1j * k * (ray[::11] @ x.T)) @ weighted, f[::11], rtol=0, atol=2e-11
        )
        angular = np.repeat(wm, 24) * (pi / 12)
        power = (
            (ETA / 2) * (k / (4 * pi)) ** 2 * (angular @ (abs(np.cross(ray, f)) ** 2).sum(axis=-1))
        )
        self.assertAlmostEqual(0.5 * np.vdot(c, z @ c).real / power, 1.0, delta=2e-10)
