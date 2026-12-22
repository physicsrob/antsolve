"""Force small assembly tiles so ordinary antennas straddle their boundaries."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver, PlaneWave, parse_program
from antsolve.design import PerfectGround
from antsolve.solvers.integrals import blocked
from antsolve.solvers.problem import Conditions, Sampling, Wires

# A four-way joint, mixed orientations, single-interval legs, two radii,
# and a vertical that can terminate on the image plane.
GEOMETRY = """CE
GW 1 3 0 0 0 0 0 .3 .001
GW 2 5 0 0 .55 0 0 .3 .001
GW 3 1 0 0 .3 .1 0 .3 .001
GW 4 1 -.1 0 .3 0 0 .3 .001
GW 5 3 .12 .02 .2 .12 .02 .5 .0015
GE
FR 0 1 0 0 240
EX 0 1 2 0 1
XQ
EN
"""


class BlockedProjection(unittest.TestCase):
    def setUp(self):
        m = parse_program(GEOMETRY).executions[0].model
        self.wires = Wires.from_model(m)
        self.sampling = Sampling.from_counts(tuple(w.n for w in m.wires), 1)
        self.ports = tuple(self.sampling.voltage_on_segment(i, 1) for i in (2, 12))

    def build(self, limit, *, conditions=Conditions(), wires=None):
        with patch.object(blocked, "_MIN_SIZE", limit), patch.object(blocked, "_TILE", 9):
            return DefaultSolver().prepare(
                wires or self.wires, self.sampling, 240e6, conditions=conditions, retain=True
            )

    def compare(self, a, b):
        torch.testing.assert_close(
            a.segment_currents_a, b.segment_currents_a, rtol=1e-10, atol=1e-12
        )
        torch.testing.assert_close(
            a.line_charge_c_per_m, b.line_charge_c_per_m, rtol=1e-9, atol=1e-18
        )
        angles = torch.tensor([0.2, 0.6, 1.5], dtype=torch.float64)
        torch.testing.assert_close(
            a.far_field(angles, angles), b.far_field(angles, angles), rtol=1e-10, atol=1e-12
        )

    def test_operator_ports_and_incidence(self):
        wave = PlaneWave(1, 35, 21, 42, 0)
        for c in (
            Conditions(),
            Conditions(ground=PerfectGround(), plane_connections=True, extended_kernel=True),
        ):
            with self.subTest(ground=c.ground):
                full = self.build(999, conditions=c)
                grid = self.build(1, conditions=c)
                self.assertTrue(grid.trial.is_sparse and grid.mean.is_sparse)
                torch.testing.assert_close(grid.trial.to_dense(), full.trial.flatten(0, 1))
                torch.testing.assert_close(grid.mean.to_dense(), full.mean)
                torch.testing.assert_close(grid.matrix, full.matrix, rtol=2e-12, atol=1e-10)
                self.compare(grid.excite(self.ports[:1]), full.excite(self.ports[:1]))
                a, b = grid.multiport(self.ports), full.multiport(self.ports)
                torch.testing.assert_close(a.admittance_s, b.admittance_s, rtol=1e-10, atol=1e-12)
                volts = torch.tensor([1, 0.4j], dtype=torch.complex128)
                self.compare(a.excite(volts), b.excite(volts))
                self.compare(grid.illuminate(wave), full.illuminate(wave))

    def test_restored_drive_uses_the_same_sparse_maps(self):
        original = DefaultSolver().simulate(GEOMETRY).results[0]
        restart = GEOMETRY.replace("EX 0", "WG\nNX\nCE Reuse\nGF\nGE\nEX 0")
        with (
            patch.object(blocked, "_MIN_SIZE", 1),
            patch.object(blocked, "_TILE", 8),
            patch.object(blocked, "basis", wraps=blocked.basis) as make,
        ):
            run = DefaultSolver().simulate(restart)
        self.assertEqual(make.call_count, 2)
        self.assertAlmostEqual(original.impedances[0], run.results[0].impedances[0], places=9)

    def test_keep_corrections_and_derivatives(self):
        radii = self.wires.radii_m
        step = replace(self.wires, radii_m=(radii[0] / 2, *radii[1:]))
        self.assertFalse(self.build(1, wires=step).trial.is_sparse)
        self.assertFalse(
            self.build(1, conditions=Conditions(cutoff_wavelengths=1.0)).trial.is_sparse
        )
        radius = radii[0].clone().requires_grad_()
        live = replace(self.wires, radii_m=(radius, *radii[1:]))
        full = self.build(1, wires=live)
        self.assertFalse(full.trial.is_sparse)
        current = full.excite(self.ports[:1]).port_currents_a
        self.assertTrue(torch.autograd.grad(current.real.sum(), radius)[0].isfinite())


class LongIntervals(unittest.TestCase):
    def test_panels_split_within_one_interaction(self):
        from antsolve.solvers.integrals import pairs

        def reaction(s):
            center = s.new_tensor([[0.04, 0.12, 0.001], [6.2, 5.7, -2.1], [0.8, 0.6, -0.1]])
            u = s.new_tensor([[1.0, 0.0, 0.0]]).expand(3, -1)
            v = s.new_tensor([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.6, 0.8, 0.0]])
            t = s.new_tensor([0.51, 0.7, 1.42])
            r = s.new_tensor([0.01, 0.02, 0.01])
            value = pairs.integrate(center, u, v, s, t, r)
            return torch.view_as_real(value).flatten()

        x = torch.tensor([0.61, 0.13, 1.53], dtype=torch.float64)
        tangent = x.new_tensor([-0.2, 0.1, 0.7])
        expected, slope = torch.func.jvp(reaction, (x,), (tangent,))
        gradient = torch.func.grad(lambda t: reaction(t).sum())(x)
        # Force boundaries inside a pair and inside a receiving panel.
        with patch.object(pairs, "_PANEL_PAIRS", 7):
            actual, forward = torch.func.jvp(reaction, (x,), (tangent,))
            reverse = torch.func.grad(lambda t: reaction(t).sum())(x)
            jac = torch.func.jacfwd(reaction)(x)
        torch.testing.assert_close(actual, expected, rtol=2e-12, atol=2e-12)
        torch.testing.assert_close(forward, slope, rtol=2e-10, atol=2e-10)
        torch.testing.assert_close(reverse, gradient, rtol=2e-10, atol=2e-10)
        torch.testing.assert_close(jac @ tangent, slope, rtol=2e-10, atol=2e-10)

    def test_power_and_currents(self):
        from antsolve.solvers.integrals import pairs

        text = """CE
GW 1 9 0 0 .51 2.1 0 .51 .002
GE 1
GN 1
FR 0 1 0 0 299.8
EX 0 1 5 0 1
RP 0 4 3 1000 0 0 20 90
EN
"""
        a = DefaultSolver().simulate(text).results[0]
        with patch.object(pairs, "_PANEL_PAIRS", 41):
            b = DefaultSolver().simulate(text).results[0]
        for left, right in (
            (a.solution.currents, b.solution.currents),
            (a.solution.accepted, b.solution.accepted),
            (a.observations[0].values, b.observations[0].values),
        ):
            np.testing.assert_allclose(left, right, rtol=5e-11, atol=1e-12)
