"""Independent modal controls and complementary bounds at a cut."""

import unittest

import numpy as np

from ...lab.transition.variational import Mesh, Sleeve, bounds
from ...physics.jacket.annulus import sheet
from .edge import Case
from .modes import matched, trial, vacuum
from .study import K0A

D = 1.5
EPS = 2.3 - 0.01j


class Cylindrical(unittest.TestCase):
    def test_limits(self):
        for x in (K0A, 0.025, 0.2, 1, 10, 100):
            np.testing.assert_allclose(matched(x, 0, D, EPS), sheet(x, D, EPS), rtol=2e-13)
        for m in (1, 2, 4):
            air = vacuum(0, m, D)
            value, _ = trial(m, D).response(air, 0, EPS)
            np.testing.assert_allclose(value, matched(0, m, D, EPS), rtol=2e-13)
        air = vacuum(1e6, 0, D)
        np.testing.assert_allclose(matched(1e6, 0, D, EPS) / air[0, 0], 2 / (1 + EPS), rtol=1e-6)
        radial, _ = trial(0, D).response(air, 1e6, EPS)
        self.assertLess(abs(radial / air[0, 0] - 1), 2e-6)

    def test_nested_modes_and_heat(self):
        for m in (0, 1, 2):
            spaces = [
                trial(m, D, transverse=False),
                *(trial(m, D, order=n) for n in (0, 1, 2, 4, 8, 16)),
            ]
            for x in (K0A, 0.2, 1, 3, 10, 100):
                air = vacuum(x, m, D)
                real = [model.response(air, x, EPS.real)[0] for model in spaces]
                exact = matched(x, m, D, EPS.real)
                self.assertLess(max(np.diff([air[0, 0], *real, exact])), 3e-13)
                self.assertLess(abs(real[-1] / exact - 1), 2e-4)
                for model in spaces:
                    value, heat = model.response(air, x, EPS)
                    self.assertGreater(heat, 0)
                    self.assertLess(abs(heat / value.imag - 1), 2e-11)

    def test_cut_and_flush(self):
        # Compare with direct epsilon weighting on the very same mesh.
        wall = Sleeve(-np.inf, 0.0, D, EPS.real)
        mesh = Mesh.build([-0.5, 0.0, 0.5], [wall], cuts=8)
        reference = bounds(mesh, [wall])
        cut = Case(0.5, 0.0)
        genuine = cut.bounds(cap=True, cuts=8)
        np.testing.assert_allclose(
            genuine, [reference.lower.item(), reference.upper.item()], rtol=1e-10
        )
        blocked = cut.bounds(cap=False, cuts=8)
        self.assertGreater(blocked[0] / genuine[1], 1.05)

        tip = Case(0.5, -0.5)
        real, blocked, one_cap, one, radial = (
            tip.bounds(cap=cap, order=n, cuts=8)
            for n, cap in ((None, True), (None, False), (1, True), (1, False), (0, False))
        )
        for first, second in zip((real, blocked, one_cap, one), (blocked, one_cap, one, radial)):
            self.assertLess(first[1], second[0])
        self.assertLess(blocked[1] / real[0], 1.003)
        self.assertGreater(one[0] / real[1], 1.058)
        self.assertLess(one[1] / real[0], 1.062)
