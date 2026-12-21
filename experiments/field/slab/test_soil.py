"""Check the complete reflected wall model on a compact, ungraded volume."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...assembly.wirecheck.system import Doublet
from ...physics.volume.wave import _sources
from ..reference import dyad, projection
from .coupling import Coupling, Sampler
from .grid import Grid
from .soil import GroundWire, ReflectedWall, Reflections, SoilSystem


class TestSoil(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        wire = Doublet(level=1, angular=1, order=8)
        cls.ground = GroundWire.assemble(
            wire, rule=projection.Rule(8, 6), medium=dyad.Rule(12, 30, 64, 26)
        )
        cls.feed = cls.ground.feed(wire, wire.angular, None)
        cls.direct = Coupling.compute(wire, Sampler((5, 4, 5)))
        cls.grid = Grid(1)
        cls.system = cls.make(0.0)
        cls.state = cls.system.solve()

    @classmethod
    def make(cls, shift):
        reflected = Reflections(cls.ground, ReflectedWall(shift=shift))
        return SoilSystem(cls.feed, cls.direct, cls.grid, reflected)

    def test_slope(self):
        h = 1e-4

        def impedance(shift):
            system = self.make(shift)
            return system.impedance(system.solve())

        centered = (impedance(h) - impedance(-h)) / (2 * h)
        assert_allclose(centered, self.system.slope(self.state), rtol=4e-6, atol=1e-8)
        delta = self.system.impedance(self.state) - self.system.feed.z0
        assert_allclose(delta, self.system.reaction(self.state), rtol=1e-8, atol=1e-9)

    def test_flux(self):
        data = self.system.powers(self.state)
        for prefix in ("", "bare_"):
            self.assertLess(abs(data[prefix + "imbalance"]), 1e-3)
            for column in ("sky_W", "ground_prop_W", "ground_evan_W"):
                self.assertGreater(data[prefix + column], 0)
        assert_allclose(
            data["heat_W"], data["extinction_W"] - data["scattered_W"], rtol=1e-7, atol=0
        )

    def test_receive(self):
        bare, delta = self.system.transmit(self.state)
        received = np.array([f for f, _ in self.system.receive()])
        assert_allclose(received, bare + delta, rtol=1e-7, atol=1e-11)

    def test_reflected_wall_self(self):
        # Test the return to the emitting cell and a distant cell by direct
        # integration at all source and receiver quadrature points.
        system = self.system
        grid = self.grid
        r = system.reflection
        rng = np.random.default_rng(21)
        a, b = (
            rng.standard_normal(grid.points.shape) + 1j * rng.standard_normal(grid.points.shape)
            for _ in range(2)
        )

        def response(x):
            return system.lift(r.self_term @ system.compress(x).ravel())

        assert_allclose((a * response(b)).sum(), (b * response(a)).sum(), rtol=1e-10)
        offset, weight = _sources(3)
        xyz = grid.points[:, None, :] + system.center + grid.h * offset
        excitation = np.zeros_like(a)
        excitation[0] = [1, 0.4j, -0.3]
        actual = response(excitation)
        for i in (0, -1):
            kernel = dyad.dyadic(xyz[i], xyz[0], lookup=self.ground.lookup)
            direct = weight @ (kernel @ np.outer(weight, excitation[0]).ravel()).reshape(-1, 3)
            self.assertLess(np.linalg.norm(actual[i] - direct) / np.linalg.norm(direct), 0.003)


if __name__ == "__main__":
    unittest.main()
