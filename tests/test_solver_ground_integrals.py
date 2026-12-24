"""Independent receiver and source integrals for a horizontal wire at λ = 1 m."""

import unittest
from dataclasses import replace

import numpy as np
import torch

from antsolve import Galerkin, parse_program
from antsolve.kernels import Plan, somnec
from antsolve.solvers import sinusoidal
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.integrals import assembly, source, windows
from antsolve.solvers.problem import Sampling
from tests.fixtures.terrain import oblique
from tests.reference.ground import SCREEN, SOMMERFELD, _Horizontal, _ray, horizontal


def measure(height, ground, table):
    event = parse_program(horizontal(height, ground)).executions[0]
    plan = Plan(event.model, ground_table=table, kh=None)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    image = assembly.fields(plan, g, spectral=False)[1]
    t = trial.flatten(0, 1)
    ref = _Horizontal(plan, g, trial, 20)
    first = _Horizontal(plan, g, trial, 12).image_matrix()
    expected = ref.image_matrix()
    actual = (t.mH @ image @ t).numpy()
    size = np.linalg.norm(expected)
    return np.linalg.norm(actual - expected) / size, np.linalg.norm(first - expected) / size


class GroundIntegralTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = somnec.generate(13, 0.005, 299.8)

    def test_sommerfeld_points_across_the_norton_boundary(self):
        for h in (0.24, 0.46, 0.58):
            with self.subTest(height=h):
                error, refinement = measure(h, SOMMERFELD, self.table)
                self.assertLess(refinement, 1e-6)
                self.assertLess(error, 1e-6)

    def test_screen_edge_inside_a_receiving_interval(self):
        error, refinement = measure(0.24, SCREEN, None)
        self.assertLess(refinement, 1e-12)
        self.assertLess(error, 1e-9)

    def test_oblique_constant_fields_before_projection(self):
        # Sample each Cartesian component, including the transverse field
        # lost in a tangent-only calculation.
        plan = Plan(replace(oblique(), ek=False), ground_table=self.table)
        g = plan.geometry()
        rows, cols = slice(11, None), slice(0, 11)
        s = g.length[rows, None] * g.center.new_tensor([-0.38, 0.25])
        points = g.center[rows, None] + g.direction[rows, None] * s[..., None]
        x, w = np.polynomial.legendre.leggauss(16)
        half = g.length[cols, None].numpy() / 2
        ids = torch.arange(plan.n**2).reshape(plan.n, plan.n)[rows, cols]
        ids = ids[:, None].expand(-1, s.shape[1], -1)
        for mirror, factor in ((False, 1), (True, np.array([1, 1, -1]))):
            pair = windows.pairs(g, ids.flatten(), image=mirror)
            delta = pair.delta + pair.u * s[..., None].expand_as(ids).reshape(-1, 1)
            axes = torch.eye(3, dtype=delta.dtype)
            constant = -torch.stack(
                [source.field(None, g, pair, delta, e)[:, 0] for e in axes], -1
            ).view(*ids.shape, 3)
            axis = g.direction[cols, None].numpy() * factor
            sites = g.center[cols, None].numpy() * factor + (half * x)[..., None] * axis
            rays = points[:, :, None, None].numpy() - sites
            e, _ = _ray(axis, rays, g.radius[rows, None, None, None].numpy())
            expected = (e * (w * half)[..., None]).sum(-2)
            np.testing.assert_allclose(constant, expected, rtol=1e-10, atol=1e-11)

    def test_geometry_derivatives_include_moving_switches(self):
        cuts = Sampling.from_counts((7,), 1)
        feed = cuts.voltage_on_segment(4, 1)
        for ground, h, axis, shift in ((SOMMERFELD, 0.46, 2, 0.0), (SCREEN, 0.24, 0, 0.025)):
            event = parse_program(horizontal(h, ground)).executions[0]
            body = _wires(event.model)
            conditions = _conditions(event, cuts, {event.job: self.table}, "free")
            if ground == SOMMERFELD:
                frequency = torch.tensor(299.8e6, dtype=torch.float64, requires_grad=True)
                with self.assertRaisesRegex(ValueError, "fixed frequency"):
                    Galerkin().prepare(body, cuts, frequency, conditions=conditions)

            def impedance(x):
                delta = torch.eye(3, dtype=x.dtype)[axis] * x
                wires = replace(body, points_m=tuple(p + delta for p in body.points_m))
                system = Galerkin().prepare(wires, cuts, 299.8e6, conditions=conditions)
                return 1 / system.excite((feed,)).port_currents_a[0]

            x = torch.tensor(shift, dtype=torch.float64, requires_grad=True)
            with self.subTest(ground=ground):
                self.assertTrue(
                    torch.autograd.gradcheck(impedance, x, eps=1e-5, rtol=1e-5, atol=1e-5)
                )
