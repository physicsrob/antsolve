"""Small, live two-body controls. No frozen predictions enter these tests."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ...physics.joint.interpolate import SIDE
from ...physics.plate.model import assemble
from ...physics.volume import wave
from ...physics.volume.vie import Cube
from .check import CENTERS, EPS
from .green import Pair
from .system import SLOPES, Metal, Samples, System


class TestSystem(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.metal = Metal(assemble(level=1, around=4, plate=6, order=10))
        cls.centers = np.array(CENTERS["nominal"])
        cls.samples = Samples.compute(cls.metal, cls.centers, 5, 6)
        cls.cube = Cube(3, SIDE, cls.metal.k)
        cls.pair = Pair(cls.cube, cls.centers, 7)
        cls.system = System(cls.samples, cls.pair)
        cls.base = cls.system.solve()

    def test_zero_contrast_and_one_body_limit(self):
        empty = System(self.samples, self.pair, (1, 1))
        state = empty.solve()
        assert_allclose(state.current, self.metal.empty, atol=1e-14)
        assert_allclose(state.moment, 0)
        assert_allclose(empty.observations(state), empty.air(), atol=1e-14)

        for idx in (0, 1):
            eps = np.ones(2, complex)
            eps[idx] = EPS[idx]
            system = System(self.samples, self.pair, eps)
            state = system.solve()
            assert_allclose(state.moment[1 - idx], 0)
            assert_allclose(
                System(self.samples, self.pair, eps, omit=True).solve().current,
                state.current,
                rtol=1e-9,
                atol=1e-14,
            )
            # Assemble the surviving block and solve its dense equations directly.
            transfer = system.maps[idx][0]
            b = np.column_stack(
                [transfer.apply(col).ravel() for col in self.samples.matrices[idx].T]
            )
            chi = eps[idx] - 1
            eq = np.block(
                [
                    [self.metal.Z, -system.alpha * chi * b.T],
                    [-b, np.eye(len(b)) - chi * self.cube.green()],
                ]
            )
            solution = np.linalg.solve(eq, np.r_[self.metal.v, np.zeros(len(b))])
            expected = np.r_[state.current, state.field[idx].ravel()]
            assert_allclose(solution, expected, rtol=1e-8, atol=1e-10)

    def test_tangents_centered(self):
        for name in SLOPES:
            with self.subTest(parameter=name):
                ev, moved = self.system.derivative(self.base, name)
                analytic = self.system.observations(ev, base=self.base, moving=moved)

                def perturb(step):
                    eps = np.asarray(EPS).copy()
                    centers = self.centers.copy()
                    if moved:
                        centers[list(moved), 0] += step
                    else:
                        eps[0 if name == "deps_A_" else 1] += step
                    model = System(self.samples, Pair(self.cube, centers, 7), eps)
                    return model.observations(model.solve())

                h = 4e-6 if moved else 2e-4
                finite = (perturb(h) - perturb(-h)) / (2 * h)
                assert_allclose(finite, analytic, rtol=3e-6, atol=1e-10)

    def test_reverse(self):
        rev = Samples(self.metal, self.samples.regions[::-1], self.samples.matrices[::-1])
        system = System(rev, Pair(self.cube, self.centers[::-1], 7), EPS[::-1])
        swapped = system.solve()
        assert_allclose(swapped.current, self.base.current, rtol=1e-8, atol=1e-14)
        assert_allclose(swapped.moment[::-1], self.base.moment, rtol=1e-8, atol=1e-14)
        powers = self.system.powers(self.base)
        self.assertGreater(powers["heat_A_W"], 0)
        self.assertGreater(powers["heat_B_W"], 0)
        self.assertLess(abs(powers["imbalance"]), 1e-3)
        omitted = System(self.samples, self.pair, omit=True)
        signal = self.system.observations(self.base) - omitted.observations(omitted.solve())
        self.assertGreater(abs(signal[0]), 1e-3)

    def test_local_power_exchange(self):
        # Remove only the irradiated body's own field from the incident field.
        # Its available work minus its radiation must equal its internal loss.
        base = self.base
        powers = self.system.powers(base)
        metal = self.system.incident(base.current)
        for i, name in enumerate("AB"):
            other = self.system.chi * base.field
            other[i] = 0
            incident = metal[i] + self.pair.apply(other)[i]
            extinct, loss, radiated = wave.powers(
                self.cube, EPS[i] - 1, incident, (base.moment[i], base.field[i])
            )
            assert_allclose(loss, powers[f"heat_{name}_W"], rtol=1e-12, atol=0)
            assert_allclose(extinct - radiated, loss, rtol=1e-8, atol=0)


if __name__ == "__main__":
    unittest.main()
