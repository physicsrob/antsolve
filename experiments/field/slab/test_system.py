"""Compact reciprocity, displacement, power and air controls for the volume formulation."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...assembly.wirecheck.system import Doublet, Feed
from .coupling import Coupling, Sampler
from .grid import Grid
from .system import System


class TestSystem(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        wire = Doublet(level=1, angular=1, order=8)
        feed = Feed(wire, wire.matrix())
        coupling = Coupling.compute(wire, Sampler((5, 4, 5)))
        cls.args = (feed, coupling, Grid(1))
        cls.system = System(*cls.args)
        cls.state = cls.system.solve()

    def test_power(self):
        p = self.system.powers(self.state)
        self.assertGreater(p["heat_W"], 0)
        self.assertGreater(p["radiated_W"], 0)
        self.assertLess(abs(p["imbalance"]), 1e-3)
        assert_allclose(p["heat_W"], p["extinction_W"] - p["scattered_W"], rtol=1e-7, atol=0)
        delta = self.system.impedance(self.state) - self.system.feed.z0
        assert_allclose(delta, self.system.reaction(self.state), rtol=1e-8, atol=1e-9)

    def test_centered(self):
        def z(**kwargs):
            system = System(*self.args, **kwargs)
            return system.impedance(system.solve())

        step = 1e-4
        slope = (z(shift=step) - z(shift=-step)) / (2 * step)
        assert_allclose(slope, self.system.slope(self.state), rtol=2e-6, atol=1e-8)
        contrast = 1e-3
        born = (z(epsilon=1 + contrast) - z(epsilon=1 - contrast)) / (2 * contrast)
        assert_allclose(born, self.system.born()[1], rtol=2e-6, atol=1e-8)

    def test_no_contrast(self):
        system = System(*self.args, epsilon=1.0)
        state = system.solve()
        assert_allclose(state.current, system.feed.j0, rtol=1e-13, atol=0)
        assert_allclose(state.moment, 0, atol=0)

    def test_reciprocity(self):
        bare, delta = self.system.transmit(self.state)
        received = np.array([f for f, _ in self.system.receive()])
        assert_allclose(received, bare + delta, rtol=1e-8, atol=1e-11)


if __name__ == "__main__":
    unittest.main()
