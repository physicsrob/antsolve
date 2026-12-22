"""Integrate circular surface interactions independently of the production reduction."""

from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.integrals import cylinder


def rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1) / 2, w / 2


def ring(z, a, b, n=100):
    """Direct quadrature of the angle around a ring, clustered at closest approach."""
    t, w = rule(n)
    chord2 = (a - b) ** 2 + 4 * a * b * np.sin(pi / 2 * t**6) ** 2
    return (np.sqrt(z[..., None] ** 2 + chord2) ** -1) @ (w * 6 * t**5)


def density(s, t):
    def factors(x):
        o = np.ones_like(x)
        f = np.stack([o, np.sin(x), np.cos(x) - 1], axis=-1)
        d = np.stack([o * 0, np.cos(x), -np.sin(x)], axis=-1)
        return f, d

    f, df = factors(s)
    g, dg = factors(t)
    return f[..., None] * g[..., None, :] - df[..., None] * dg[..., None, :]


def direct(x, y, a, b, *, joined):
    """Area integral over two axial coordinates, split into two triangles.

    On a self panel integrate toward the whole diagonal. On a joined pair
    integrate toward the shared corner. All distances are inside the range
    of the full correction so the cutoff does not enter this reference.
    """
    u, wu = rule(56)
    v, wv = rule(26)
    r = u[:, None] ** 5
    w = 5 * u[:, None] ** 4 * wu[:, None] * wv[None, :]

    def term(s, t, z, jacobian):
        line = 0.5 / np.hypot(z, a) + 0.5 / np.hypot(z, b)
        k = ring(z, a, b) - line
        return np.einsum("ij,ijab->ab", w * jacobian * k, density(s, t))

    if joined:

        def triangle(p, q):
            return term(x * (p - 0.5), y * (0.5 - q), x * p + y * q, x * y * r)

        return triangle(r, r * v) + triangle(r * v, r)
    lo = x * ((1 - r) * v - 0.5)
    m = term(lo + x * r, lo, x * r, x * x * (1 - r))
    return m + m.T


def interaction(x, y, a, b, *, joined, reverse=False):
    u = torch.tensor([[1.0, 0.0, 0.0]], dtype=torch.float64)
    delta = (x + y) / 2 * u if joined else u * 0
    lengths = tuple(torch.as_tensor(d, dtype=u.dtype).reshape(1) for d in (x, y, a, b))
    return cylinder._pairs(delta, u, -u if reverse else u, *lengths, 12, False)[0]


class CylinderSurface(unittest.TestCase):
    def test_coaxial_ring(self):
        z = np.geomspace(1e-10, 0.3, 33)
        for b in (0.007, 0.01, 0.0101):
            a = 0.01
            expected = ring(z, a, b, 256) - 0.5 / np.hypot(z, a) - 0.5 / np.hypot(z, b)
            actual = cylinder._static(*map(torch.as_tensor, (z * z, np.float64(a), np.float64(b))))
            np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-11)

    def test_self_and_joined(self):
        for x, y, a, b, joined in [
            (0.106, 0.106, 0.008, 0.008, False),
            (0.061, 0.048, 0.009, 0.009, True),
            (0.048, 0.061, 0.007, 0.009, True),
        ]:
            with self.subTest(x=x, a=a):
                value = direct(x, y, a, b, joined=joined)
                for reverse in (False, True):
                    expected = value * [-1, 1, -1] if reverse else value
                    actual = interaction(x, y, a, b, joined=joined, reverse=reverse)
                    np.testing.assert_allclose(actual, expected, rtol=3e-8, atol=2e-13)

    def test_shared_corner_slope(self):
        def reference(x):
            return direct(x, 0.048, 0.009, 0.007, joined=True)

        x = 0.061
        h = 1e-5
        slope = (reference(x + h) - reference(x - h)) / (2 * h)
        computed = torch.autograd.functional.jacobian(
            lambda z: interaction(z, 0.048, 0.009, 0.007, joined=True),
            torch.tensor(x, dtype=torch.float64),
        )
        np.testing.assert_allclose(computed, slope, rtol=2e-6, atol=1e-11)

    def test_smooth_rectangles_and_taper_boundaries(self):
        # Four smooth orders, both ends of the taper, and a pair too close
        # for a tensor rule. All dimensions are electrical lengths.
        d = torch.tensor([0.22, 0.30, 0.36, 0.47, 0.24, 0.72, 0.02], dtype=torch.float64)
        x = d.new_tensor([0.008, 0.045, 0.12, 0.215, 0.012, 0.012, 0.05])
        y = 0.55 * x
        a, b = torch.full_like(d, 0.012), torch.full_like(d, 0.018)
        self.assertEqual(
            [ids.tolist() for _, _, ids in cylinder._rules(d, x, y, a + b, 12)],
            [[0], [1], [2], [3, 4, 5], [6]],
        )
        u = d.new_tensor([0.6, 0.8, 0]).expand(len(d), 3)
        v = d.new_tensor([0, -0.8, 0.6]).expand(len(d), 3)
        z = torch.zeros_like(d)

        def integrate(data, order, ek):
            distance, width, radius = data
            blocks = []
            for method, n, i in cylinder._rules(d, x, y, a + b, 12):
                if method is cylinder._smooth:
                    delta = torch.stack((distance, z, z), -1)
                    args = (delta, u, v, width, y, radius, b)
                    blocks.append(method(*(q[i] for q in args), order or n, ek))
            return torch.cat(blocks)

        for ek in (False, True):
            inputs = tuple(q.clone().requires_grad_() for q in (d, x, a))
            actual, ref = (integrate(inputs, n, ek) for n in (None, 32))
            torch.testing.assert_close(actual, ref, rtol=1e-10, atol=5e-15)
            left = torch.autograd.grad(actual.sum(), inputs)
            right = torch.autograd.grad(ref.sum(), inputs)
            torch.testing.assert_close(left, right, rtol=1e-8, atol=1e-11)

    def test_skew_angular_moments(self):
        """Obtain the transverse Taylor coefficients by averaging actual rings."""
        # One skew pair of rings. The axial and reduced contributions
        # are known separately. Expand only the transverse displacement.
        phi = np.arange(24) * 2 * pi / 24
        u = np.array([1.0, 0.0, 0.0])
        v = np.array([0.0, 0.6, 0.8])
        a, b = 0.008, 0.011
        p = a * np.column_stack((phi * 0, np.cos(phi), np.sin(phi)))
        q = b * np.column_stack((np.sin(phi), 0.8 * np.cos(phi), -0.6 * np.cos(phi)))
        r = np.array([0.025, 0.045, 0.038])
        base = r @ r + a * a + b * b
        ka = 2 * (p[:, None] - q[None, :]) @ r
        kb = -2 * p @ q.T
        kb0 = -2 * a * b * np.cos(phi)
        axial = ring(np.array([np.linalg.norm(r)]), a, b)[0]
        line = sum(0.5 / np.sqrt(r @ r + radius**2) for radius in (a, b))
        for ek in (False, True):
            terms = 3 / 8 * (ka**2).mean() / base**2
            if ek:
                terms += 3 / 8 * ((kb**2).mean() - (kb0**2).mean()) / base**2
                terms -= 15 / 16 * (ka**2 * kb).mean() / base**3
                terms += 35 / 128 * (ka**4).mean() / base**4
            expected = axial - line + terms / np.sqrt(base)
            args = map(torch.as_tensor, (r, u, v, np.float64(a), np.float64(b)))
            actual = cylinder._off_axis(*args, ek)
            np.testing.assert_allclose(actual.item(), expected, rtol=5e-12, atol=1e-13)
