"""Numerical tests of the close straight-panel reactions."""

import unittest

import numpy as np
from scipy.integrate import quad_vec

from .mast import K
from . import parallel


class Moments(unittest.TestCase):
    def test_short_series(self):
        length = 0.42
        a = np.array([-0.21, -0.42, 0.0, 0.1, 12.0, -12.6, -2.14])
        r2 = np.array([0.0031, 0.0084, 0.021, 0.076]) ** 2
        y = np.array([1.0, 0.5, 0.72, -0.9]) * np.sqrt(r2)
        value = parallel.integrals(length, a, r2, y)

        def original(u):
            r = np.sqrt((a[:, None] + u * length) ** 2 + r2)
            v = np.exp(-1j * K * r) / (4 * np.pi * r)
            d = -y * (1 + 1j * K * r) * v / r**2
            return (
                np.stack((v, d), axis=-1)[..., None]
                * length
                * np.array([(1 - u) * (1 - 2 * u), 4 * u * (1 - u), u * (2 * u - 1)])
            )

        exact = quad_vec(original, 0, 1, epsabs=1e-12, epsrel=2e-14)[0]
        np.testing.assert_allclose(value, exact, rtol=5e-10, atol=1e-12)

    def test_panel_against_original_projection(self):
        from experiments.bends import geometry, surface
        from .mast import Mast
        from . import reactions

        # Keep the endpoint at the previous control clearance. This
        # comparison can afford direct axial sampling in both variables.
        gap = 0.05
        path = geometry._Path((0, 0.025, 8.77), (0, 0, -1), (0, 1, 0))
        path.line(1.26, 3)
        tube = path.tube(7.1e6)
        rod = Mast(15, 3)
        m = 2
        maps = surface._maps(tube, m, True)
        actual = np.zeros((2, maps[0].shape[1], rod.size), complex)
        reference = np.zeros_like(actual)
        rule = reactions.Rule(axial=12, around=12, radial=12, ratio=1.5)
        for i, u, phi, w in reactions.samples(tube, gap, rule):
            j = i == 1
            if j.any():
                xyz, q = reactions.tests(tube, m, maps, i[j], u[j], phi[j], w[j])
                for slot, (cs, sn) in enumerate(reactions._moments(rod, xyz, gap, rule, True)):
                    reactions._reduce(rod, q, cs, sn, reference[slot])
        parallel.straight(tube, 1, m, maps, rod, gap, parallel.Rule(48, 12, 12), actual)
        for a, r in zip(actual, reference, strict=True):
            self.assertLess(np.linalg.norm(a - r) / np.linalg.norm(r), 1e-8)

    def test_close_panel_slope(self):
        from experiments.bends import geometry, surface
        from .mast import Mast

        # An arbitrary prescribed-current panel, without an antenna solve.
        path = geometry._Path((0, 0.025, 7.37), (0, 0, 1), (0, 1, 0))
        path.line(1.26, 3)
        tube = path.tube(7.1e6)
        maps = surface._maps(tube, 2, True)
        rod = Mast(21, 12)

        def evaluator(distance):
            out = np.zeros((2, maps[0].shape[1], rod.size), complex)
            parallel.straight(tube, 1, 2, maps, rod, distance, parallel.Rule(72, 14, 10), out)
            return out

        step = 2e-7
        exact = evaluator(0.004)[1]
        high = evaluator(0.004 + step)[0]
        low = evaluator(0.004 - step)[0]
        diff = (high - low) / (2 * step)
        # Include the last cosine and sine separately from the strong mean.
        modes = rod.split(np.arange(rod.size))
        for x in (np.arange(rod.size), *(ix[-2:].ravel() for ix in modes)):
            error = np.linalg.norm(diff[:, x] - exact[:, x]) / np.linalg.norm(exact[:, x])
            self.assertLess(error, 1e-6)


class Support(unittest.TestCase):
    def test_support_power_at_full_order(self):
        from experiments.bends import fields
        from .mast import Mast
        from .narrow_system import Support
        from .cylinders import FINE
        from .tables import ETA

        rod = Mast(96, 16)
        support = Support(rod, FINE)
        rng = np.random.default_rng(787)
        c = rng.normal(size=(rod.size, 2)) @ np.array([1, 1j])
        power = 0.0
        for phase, indices in enumerate(support.rows):
            q = c[indices]
            z = support.operators[(phase + 1) // 2]
            power += np.vdot(q, z @ q).real / 2
        t, p, w = fields.sphere(12)
        f = fields.field(K, rod.elements(c, 0.004, extra=16), t, p)
        self.assertGreater(power, 0)
        self.assertLess(abs(fields.norm2(f, w) / (2 * ETA * power) - 1), 1e-8)

    def test_eliminate_support_and_restore_currents(self):
        from experiments.bends import geometry
        from .mast import Mast
        from .system import Doublet, Feed
        from .narrow_system import Support
        from .cylinders import FINE
        from .tables import number

        path = geometry._Path((0, -0.025, 8.75), (0, 0, -1), (1, 0, 0))
        path.line(1.26, 3)
        path.arc(0.005, (0, 1, 0), 1)
        path.line(0.040, 2, drive=True)
        path.arc(0.005, (0, 0, 1), 1)
        path.line(1.26, 3)

        class Hairpin(Doublet):
            tube = path.tube(7.1e6)

        wire = Hairpin()
        n = len(wire.select(wire.angular))
        rng = np.random.default_rng(14)
        z = 100 * np.eye(n) + 1j * rng.normal(size=(n, n))
        z += z.T
        parent = Mast(12, 2)
        x = 1e-5 * (
            rng.normal(size=(2, parent.size, n)) + 1j * rng.normal(size=(2, parent.size, n))
        )
        choices = ((2, 12, 2), (1, 9, 1))
        for m, count, cut in choices:
            feed = Feed(wire, z, m)
            s = Support(parent, FINE, axial=count)
            rod = Mast(count, cut)
            ix = parent.select(rod)
            cross = x[:, ix, :][:, :, feed.cols]
            gap = 0.008
            expected = feed.loaded(rod, rod.matrix(FINE), cross, gap)
            _, correction = next(s.corrections(x[0], [cut]))
            actual = s.response(feed, cut, correction, x, gap)
            for k in ("Z", "delta", "slope", "C", "D", "Fp", "Fq"):
                np.testing.assert_allclose(
                    number(actual, k), number(expected, k), rtol=1e-8, atol=1e-10
                )
