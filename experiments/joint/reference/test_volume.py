"""Small live tests of the independent volume calculation."""

import unittest

import numpy as np

from ...physics.joint.coupling import Metal, Volume, solve
from ...physics.joint.interpolate import CENTER, SIDE
from ...physics.plate.model import assemble
from ...physics.volume.vie import Cube
from .volume import Context, VolumeSystem


class VolumeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        metal = Metal(assemble(level=1, around=4, plate=4, order=8))
        cls.context = Context.sample(metal, CENTER, order=6, field_order=5)
        cls.cube = Cube(4, SIDE, metal.k, order=5)
        cls.chi = 1 - 0.2j
        cls.system = VolumeSystem(cls.context, cls.cube, CENTER, cls.chi)
        cls.base = cls.system.solve()

    def test_independent_elimination_and_reaction(self):
        ctx = self.context
        body = Volume(self.cube, ctx.region, ctx.operator, self.chi)
        check = solve(ctx.metal, body, tol=1e-11)
        np.testing.assert_allclose(self.base.current, check.current, rtol=5e-8, atol=1e-13)
        np.testing.assert_allclose(self.base.field, check.state[1], rtol=5e-9, atol=1e-11)
        gradients = body.gradients(check)
        for index, motion in enumerate((False, True)):
            derivative = self.system.derivative(self.base, motion=motion)
            dz = self.system.observables(derivative, base=self.base, motion=motion)[0]
            np.testing.assert_allclose(dz, gradients[index], rtol=1e-8)
        self.assertLess(abs(self.system.powers(self.base)["imbalance"]), 1e-7)

    def test_centered_perturbations(self):
        for motion, step in ((False, 1e-3), (True, 1e-4)):
            slope = self.system.derivative(self.base, motion=motion)
            expected = self.system.observables(slope, base=self.base, motion=motion)

            def value(h):
                x = np.add(CENTER, [h if motion else 0, 0, 0])
                chi = self.chi if motion else self.chi + h
                trial = VolumeSystem(self.context, self.cube, x, chi)
                return trial.observables(trial.solve())

            errors = []
            for h in (step, step / 2):
                derivative = (value(h) - value(-h)) / (2 * h)
                errors.append(np.max(abs(derivative / expected - 1)))
            self.assertLess(errors[1], min(errors[0] / 2, 2e-5))

    def test_zero_contrast(self):
        s = VolumeSystem(self.context, self.cube, CENTER, 0.0)
        base = s.solve()
        movement = s.derivative(base, motion=True)
        np.testing.assert_allclose(s.observables(base), s.air(), rtol=1e-12)
        np.testing.assert_allclose(s.observables(movement, base=base, motion=True), 0)
        slope = s.derivative(base, motion=False)
        measured = s.observables(slope, base=base)[0]
        # First-order detuning can be predicted from air alone.
        fields = s.incident(s.metal.empty) * s.metal.z0
        expected = -s.alpha * np.sum(fields**2)
        np.testing.assert_allclose(measured, expected, rtol=1e-8)


if __name__ == "__main__":
    unittest.main()
