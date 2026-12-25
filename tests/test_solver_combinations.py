"""Joint EK, KH and ground transitions in loaded Galerkin wire equations."""

import unittest
from dataclasses import replace

import torch

from antsolve import Galerkin
from antsolve.kernels import somnec
from tests.reference.ground import SCREEN, SOMMERFELD, _elbow, wire_matrix


class ExtendedKernelCrossings(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = somnec.generate(13, 0.005, 299.8)

    def test_loaded_elbow_at_the_screen_and_sommerfeld_transitions(self):
        for ground, parts in ((SCREEN, 1), (SCREEN, 2), (SOMMERFELD, 1)):
            with self.subTest(ground=ground, parts=parts):
                wires, sampling, conditions, wave = _elbow(ground, parts, self.table)
                system = Galerkin().prepare(
                    wires, sampling, 299.8e6, conditions=conditions, retain=True
                )
                trial = system.trial
                # Resolve the same EK and KH transitions with higher-order quadrature.
                matrix, mean = wire_matrix(system.plan, system.geometry, trial, order=24)
                expected = system.loads.galerkin(matrix, mean, trial)
                self.assertLess((system.matrix - expected).norm() / expected.norm(), 5e-10)
                coeff = torch.linalg.solve(expected, system._incident(wave))
                reference = trial[:, 0] @ coeff
                a, _, c = system.illuminate(wave)._abc
                self.assertLess((a + c - reference).norm() / reference.norm(), 5e-10)

    def _measurements(self, ground):
        """Translate the elbow through a screen rim or the Sommerfeld/Norton switch."""
        wires, sampling, conditions, _ = _elbow(ground, table=self.table)
        feed = sampling.voltage_on_segment(4, 1)
        axis = torch.eye(3, dtype=torch.float64)[0 if ground == SCREEN else 2]

        def measurements(radii_mm, shift_m=0.0):
            body = replace(
                wires,
                points_m=tuple(p + axis * shift_m for p in wires.points_m),
                radii_m=tuple(radii_mm * 1e-3),
            )
            system = Galerkin().prepare(body, sampling, 299.8e6, conditions=conditions)
            response = system.excite((feed,))
            return 1 / response.port_currents_a[0], 1e3 * response.loss_w

        return measurements

    def test_radii_derivatives_at_the_loaded_elbow_with_ek_and_kh(self):
        measurements = self._measurements(SCREEN)
        radii = torch.tensor([3.0, 0.7], dtype=torch.float64, requires_grad=True)
        # Radius is in mm. A micrometre resolves the small resistive
        # derivative above roundoff in the short terminal intervals.
        self.assertTrue(torch.autograd.gradcheck(measurements, radii, eps=1e-3, rtol=1e-5))

    def test_joint_ground_and_cutoff_derivatives(self):
        for ground in (SCREEN, SOMMERFELD):
            with self.subTest(ground=ground):
                measurements = self._measurements(ground)

                def measure(x):
                    z, loss = measurements(x[:2], x[2])
                    return torch.stack((z.real, z.imag, loss))

                x = torch.tensor([3.0, 0.7, 0.002], dtype=torch.float64, requires_grad=True)
                jac = torch.autograd.functional.jacobian(measure, x)
                with torch.no_grad():
                    steps = x.new_tensor([1e-4, 1e-4, 2e-6])
                    diff = torch.stack(
                        [
                            (measure(x + d) - measure(x - d)) / (2 * h)
                            for d, h in zip(steps.diag(), steps, strict=True)
                        ],
                        1,
                    )
                torch.testing.assert_close(jac, diff, atol=2e-7, rtol=1e-6)
                with torch.autograd.forward_ad.dual_level():
                    v = x.new_tensor([1.0, 0.7, 0.03])
                    live = torch.autograd.forward_ad.make_dual(x.detach(), v)
                    _, tangent = torch.autograd.forward_ad.unpack_dual(measure(live))
                torch.testing.assert_close(jac @ v, tangent, atol=1e-9, rtol=1e-9)
