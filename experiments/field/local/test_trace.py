"""Prescribed currents check the jump, branch limits and exterior fields without a solve."""

from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import fields, round
from antsolve.solvers.joint.types import Currents, ETA

from .integrate import missing_orders, unresolved
from .trace import Trace, basis, cylinder, tangent


def prescribed(sign, m, *, first=(0.6, 0.8, 0), y=0.0, seed=412):
    path = round.Path((0, y, -sign * 0.31), (0, 0, sign), first)
    tube = path.line(0.31, 1).line(0.43, 1).line(0.16, 1).tube(0.006, m=m)
    gen = np.random.default_rng(seed)
    j = 0.001 * (gen.standard_normal(tube.n) + 1j * gen.standard_normal(tube.n))
    return Currents(tube, torch.zeros(3, dtype=torch.float64), torch.tensor(j))


class SurfaceTrace(unittest.TestCase):
    def test_unrepresented_modes_need_only_the_off_leg_sources(self):
        phi = np.arange(12) * 2 * pi / 12
        for m in (0, 1, 2):
            bodies = prescribed(1, m), prescribed(1, 2, y=0.041, seed=27)
            trace = Trace(bodies, 2.9, 0.0)
            full = trace.evaluate([0.215], phi)
            expected = unresolved(full, phi, m)
            observed = missing_orders(trace, np.array([1]))
            self.assertGreater(expected[0, 1], 1e-14)
            np.testing.assert_allclose(observed, expected, rtol=1e-9, atol=1e-22)

    def test_complex_fields_across_a_cut(self):
        # Compare both signs of the axis and an oblique angular frame.
        # The ordinary evaluator integrates a differentiated Green function.
        k = 2.9
        phi = np.arange(7) * 2 * pi / 7
        for sign, m in ((1, 0), (1, 2), (-1, 2)):
            bodies = prescribed(sign, m), prescribed(1, 1, y=0.055, seed=27)
            trace = Trace(bodies, k, 0.0)
            z = sign * np.array([-0.0014, 0.0, 0.00001, 0.16])
            for h in (0.004, 0.00015):
                points = cylinder(z, 0.0, trace.leg.a + h, phi)
                reference = tangent(fields.near(bodies, k, points)[0].numpy(), phi)
                actual = trace.evaluate(z, phi, h=h)
                for j in range(2):
                    delta = actual[..., j] - reference[..., j]
                    error = np.linalg.norm(delta) / np.linalg.norm(reference[..., j])
                    self.assertLess(error, 1e-8, (sign, m, h, j, error))

    def test_known_jump_and_two_sided_limit(self):
        # A single highest sine coefficient changes by 1 mA across z=0.
        # In this source basis the charge variable is q=2 pi a div J/k.
        body = prescribed(1, 2, first=(1, 0, 0))
        body.j.zero_()
        p = 5
        jump = 0.0008 - 0.0006j
        body.j[3 * p + 4] = jump
        trace = Trace((body,), 0.56, 0.0)
        a = trace.leg.a
        expected = np.zeros(5, dtype=complex)
        expected[4] = -1j * ETA * jump / (4 * pi**2 * a)
        np.testing.assert_allclose(trace.leg.log_amplitudes[1], expected, atol=1e-14, rtol=0)
        phi = np.arange(9) * 2 * pi / 9
        amp = basis(phi, 2) @ expected
        with self.assertRaisesRegex(ValueError, "finite part"):
            trace.evaluate([0.0], phi)
        constant = trace.evaluate([0.0], phi, finite_part=True)[0]
        for sign in (1, -1):
            d = a * np.array([1e-3, 1e-5, 1e-7, 1e-8])
            regular = trace.evaluate(sign * d, phi)
            regular[..., 0] -= np.log(8 * a / d)[:, None] * amp
            err = np.max(abs(regular - constant), axis=(1, 2))
            # The hoop field has a d log(d) cusp even though it is finite.
            # Integrating the m=2 static ring kernel once gives the factor
            # log(8/t)+1-2(1+1/3). The small vector term scales as (ka/m)^2.
            t = d[-2] / a
            leading = sign * 2 * t * (np.log(8 / t) + 1 - 8 / 3) * expected[4] * np.cos(2 * phi)
            np.testing.assert_allclose(
                regular[-2, :, 1] - constant[:, 1], leading, rtol=1e-4, atol=1e-13
            )
            self.assertLess(err[-1] / err[0], 1e-3)
            self.assertLess(err[-1] / np.max(abs(amp)), 3e-6)

    def test_continuous_charge_has_no_interior_log(self):
        body = prescribed(-1, 1)
        body.j.zero_()
        body.j[2 * 3 + 1 : 5 * 3 : 3] = 0.001 + 0.0005j
        trace = Trace((body,), 1.7, 0.0)
        np.testing.assert_array_equal(trace.leg.log_amplitudes[1:-1], 0)
        z = trace.leg.cuts[1]
        phi = np.array([0.78, 1.3])
        center = trace.evaluate([z], phi, finite_part=True)
        near = trace.evaluate([z - 1e-9, z + 1e-9], phi)
        self.assertLess(np.max(abs(near - center)), 1e-7)


if __name__ == "__main__":
    unittest.main()
