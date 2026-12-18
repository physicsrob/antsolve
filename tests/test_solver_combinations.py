"""Joint EK, KH and ground transitions in loaded Galerkin wire equations."""

from dataclasses import replace
from math import hypot, sqrt
import unittest
from unittest.mock import patch

import torch

from experiments.galerkin import sinusoidal
from experiments.solvers import Galerkin
from experiments.solvers.deck import _conditions, _wires
from experiments.solvers.problem import Sampling
from necneo import parse_program
from necneo.kernels import Plan, somnec
from tests.test_solver_ground_integrals import SCREEN, SOMMERFELD


def _elbow(ground, parts=1, table=None):
    h, kh = (0.14, 0.327) if ground == SCREEN else (0.47, 0.981)
    text = f"""CE
GW 1 7 -.34 0 {h} .01 0 {h} .003
GW 2 5 .01 0 {h} .18 .10 {h + .06} .0007
GE 1
{ground}
EK
KH 0 0 0 0 {kh}
LD 2 1 0 0 120 2e-8 0
LD 5 0 0 0 1e6
LD 3 2 2 4 220 3e-8 0
FR 0 1 0 0 299.8
EX 2 1 1 0 50 67 30 0 0 .55
XQ
EN
"""
    event = parse_program(text).executions[0]
    sampling = Sampling.from_counts((7, 5), parts)
    conditions = _conditions(event, sampling, {event.job: table}, "free")
    return _wires(event.model), sampling, conditions, event.incident


class ExtendedKernelCrossings(unittest.TestCase):
    def test_loaded_elbow_at_the_screen_and_sommerfeld_transitions(self):
        table = somnec.generate(13, 0.005, 299.8)
        for ground, parts in ((SCREEN, 1), (SCREEN, 2), (SOMMERFELD, 1)):
            with self.subTest(ground=ground, parts=parts):
                wires, sampling, conditions, wave = _elbow(ground, parts, table)
                system = Galerkin().prepare(
                    wires, sampling, 299.8e6, conditions=conditions, retain=True
                )
                plan, g, trial = system.plan, system.geometry, system.trial
                self.assertIsNotNone(sinusoidal._ground_cuts(plan, g))
                kh = sinusoidal._cutoff_cuts(plan, g, plan.kh)
                self.assertTrue((kh.abs() < g.length[:, None] / 2).any())

                # At lambda = 1 m the thin leg exits the thick leg's EK cylinder
                # at distance sqrt(a1² - a2²) / sin(angle) from the joint.
                i = 7 * parts
                sine = hypot(0.10, 0.06) / hypot(0.17, 0.10, 0.06)
                cut = g.length[:, None].clone()
                cut[i] = sqrt(0.003**2 - 0.0007**2) / sine - g.length[i] / 2
                with patch.object(sinusoidal, "_ek_cuts", return_value=cut):
                    matrix, mean = sinusoidal.galerkin_matrix(
                        plan, g, trial, order=28, cutoff=plan.kh
                    )
                expected = system.loads.galerkin(matrix, mean, trial)
                self.assertLess((system.matrix - expected).norm() / expected.norm(), 1e-8)
                coeff = torch.linalg.solve(expected, system._incident(wave))
                reference = trial[:, 0] @ coeff
                a, _, c = system.illuminate(wave)._abc
                self.assertLess((a + c - reference).norm() / reference.norm(), 1e-8)

    def test_two_crossings_of_the_image_axis_only(self):
        text = """CE
GW 1 3 -.12 0 .12 -.22 0 .22 .003
GW 2 3 .02 0 .08 .14 0 .08 .0007
GE 1
GN 1
EK
FR 0 1 0 0 299.8
EX 0 1 2 0 1
XQ
EN
"""
        model = parse_program(text).executions[0].model
        plan = Plan(model)
        g = plan.geometry()
        cuts = sinusoidal._ek_cuts(plan, g)
        # The reflected axis x = z crosses at the receiver's midpoint.
        half = sqrt(2 * (0.003**2 - 0.0007**2))
        local = cuts[4, cuts[4].abs() < g.length[4] / 2]
        torch.testing.assert_close(
            local.sort().values, g.length.new_tensor([-half, half]), rtol=0, atol=1e-13
        )
        equal = plan.geometry(radii=g.radius.new_tensor([0.003, 0.003]))
        self.assertIsNone(sinusoidal._ek_cuts(plan, equal))
        for variant in (replace(model, ground=-1), replace(model, ek=False)):
            self.assertIsNone(sinusoidal._ek_cuts(Plan(variant), g))

    def test_radii_derivatives_include_the_motion_of_the_ek_boundary(self):
        wires, sampling, conditions, _ = _elbow(SCREEN)
        feed = sampling.voltage_on_segment(4, 1)

        def measurements(radii_mm):
            body = replace(wires, radii_m=tuple(radii_mm * 1e-3))
            system = Galerkin().prepare(body, sampling, 299.8e6, conditions=conditions)
            response = system.excite((feed,))
            return 1 / response.port_currents_a[0], 1e3 * response.loss_w

        radii = torch.tensor([3.0, 0.7], dtype=torch.float64, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(measurements, radii, eps=1e-5, rtol=1e-5))
