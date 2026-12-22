"""Reference integrals for the corrections that follow analytical wire edges."""

import unittest
from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import torch

from experiments.integration import derivative_controls, ground_controls, guide_reference
from experiments.integration.overlap import radial_reference
from experiments.integration.study import line_map
from antsolve import parse_program
from antsolve.kernels import NEC2, Plan, somnec
from antsolve.solvers.integrals import assembly, extended, soil, source
from antsolve.solvers.integrals.windows import Pair, clipped, pairs, radial
from tests.test_solver_ground_integrals import SCREEN, SOMMERFELD, horizontal
from tests.test_solver_ground_reflection import _ray
from tests.test_solver_radii_weak import _junction, _weak


def real(x):
    return torch.as_tensor(x, dtype=torch.float64)


class LocalIntegrals(unittest.TestCase):
    def test_mixed_ek_ends_inside_and_outside_the_source(self):
        # Alternate the two EK end masks independently. In the inner rows
        # a 0.5 mm receiving wire passes through a 3 mm source cylinder.
        j = torch.arange(8)
        p = Pair(
            real([[0.018, 0.001, 0.0]] * 4 + [[0.017, -0.005, 0.01]] * 4),
            real([[0.6, 0.8, 0.0]] * 8),
            real([[1.0, 0.0, 0.0]] * 8),
            real([0.025] * 8),
            real([0.020] * 8),
            real([0.0005] * 8),
            j,
        )
        plan = SimpleNamespace(ek=True, ek_ends={-1: j % 2 == 1, 1: j % 4 >= 2})
        g = SimpleNamespace(radius=real([0.003] * 8))
        lo, hi = radial(p, g.radius)
        self.assertTrue((lo[:4] != hi[:4]).all())
        self.assertTrue((lo[4:] == hi[4:]).all())
        s = real([0.001] * 8)
        d, b = extended._terms(plan, g, p, s, 12)
        self.assertTrue((b[j % 4 == 0] == 0).all())
        _, slope = torch.func.jvp(
            lambda x: extended._terms(plan, g, p, x, 12)[1], (s,), (torch.ones_like(s),)
        )
        delta = p.delta + p.u * s[:, None]
        reduced = source.field(None, None, p, delta, p.u)
        actual = source.EK_RATIO * reduced + 1j * NEC2.field_scale * (d - slope)
        expected = source.field(plan, g, p, delta, p.u)
        torch.testing.assert_close(actual, expected, rtol=2e-11, atol=1e-8)

    def test_mixed_length_projection_differentiates_each_interval_once(self):
        # Short, ordinary, at KH, then another short source with a different radius.
        along = real([[0.0, 0.0, 1.0]]).expand(4, 3)
        x = real([[0.01, 0.04, 0.03], [0.11, 0.22, 0.15], [0.4, 0.0, 0.0], [0.04, -0.05, 0.22]])
        unit = real([[0.6, 0.8, 0.0]]).expand(4, 3)
        half = real([1e-4, 0.025, 0.003, 0.001])
        p = Pair(x, unit, along, half, half, real([0.0002, 0.0004, 0.0, 0.0003]), torch.arange(4))

        def field(d, i=slice(None)):
            q = p.select(i)
            return source.field(None, None, q, d[i], (0.2 + 0.4j) * q.u, cutoff=0.4)

        def separate(d):
            return torch.cat([field(d, slice(i, i + 1)) for i in range(4)])

        with patch.object(source, "electric", wraps=source.electric) as evaluate:
            result = field(x)
            self.assertEqual(evaluate.call_count, 1)
            self.assertEqual(len(evaluate.call_args.args[0]), 2)
        torch.testing.assert_close(result, separate(x), rtol=1e-12, atol=1e-13)
        self.assertEqual(result[2, 1].item(), 0)
        for f in (field, separate):
            d = x.clone().requires_grad_()
            (slope,) = torch.autograd.grad(f(d).real.sum(), d)
            _, tangent = torch.func.jvp(f, (x,), (unit,))
            torch.testing.assert_close(
                (unit * slope).sum(-1), tangent.real.sum(-1), rtol=2e-10, atol=2e-12
            )

    def test_current_element_against_direct_dyadic(self):
        p = Pair(
            real([[0.25, 0.03, 0.02], [0.0, 0.0, 0.0], [0.025, 0.16, 0.013]]),
            real([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 0.6, 0.8]]),
            real([[0.0, 1.0, 0.0], [0.8, 0.6, 0.0], [0.0, 1.0, 0.0]]),
            real([0.03, 0.02, 0.07]),
            real([0.05, 0.02, 0.035]),
            real([0.003, 0.002, 0.001]),
            torch.arange(3),
        )
        lo, hi = clipped(p, 0.14)
        self.assertEqual(lo[0], hi[0])
        self.assertEqual(lo[1], -p.S[1])
        self.assertEqual(hi[1], p.S[1])
        self.assertGreater(hi[2], lo[2])
        self.assertLess(hi[2], p.S[2])
        # Integrate the single-dipole field numerically in Cartesian
        # coordinates for the two off-axis rays, including a long receiver.
        p = p.select(torch.tensor([0, 2]))
        d, u, v, S, T, a = (x.numpy() for x in p[:-1])
        x, w = np.polynomial.legendre.leggauss(36)
        s = S[:, None] * x
        ray = d[:, None, :] + s[:, :, None] * u[:, None, :]
        field, _ = _ray(v[:, None, :], ray, a[:, None])
        projection = -(field * u[:, None, :]).sum(-1) * (2 * np.pi / NEC2.two_pi)
        phase = NEC2.two_pi * s
        f = np.stack((np.ones_like(s), np.sin(phase), np.cos(phase) - 1), -1)
        left = (projection[:, :, None] * f * (S[:, None] * w)[:, :, None]).sum(1)
        moment = (
            2
            * T[:, None]
            * np.stack((np.ones_like(T), np.zeros_like(T), np.sinc(NEC2.two_pi * T / np.pi) - 1), 1)
        )
        np.testing.assert_allclose(
            source.element(p).numpy(), left[:, :, None] * moment[:, None, :], rtol=2e-10, atol=2e-12
        )

    def test_charge_at_an_unequal_three_way_joint(self):
        system = _junction((0.0025, 0.004, 0.0018))
        weak = _weak(system, 24)[0]
        tested, _ = line_map(system.plan, system.geometry, system.trial)
        actual = (tested @ system.trial.flatten(0, 1)).numpy()
        self.assertLess(np.linalg.norm(actual - weak) / np.linalg.norm(weak), 2e-9)

    def test_phase_translation_on_long_sources(self):
        z, r, h = real([0.02, -0.2, 0.7]), real([0.03, 0.005, 0.02]), real([0.17, 0.33, 0.29])
        x, w = np.polynomial.legendre.leggauss(24)
        actual = source.potential(z, r, h, harmonics=True)
        # Independent hyperbolic substitution centered at the receiver.
        bounds = np.arcsinh(
            (np.array([-1.0, 1.0]) * h[:, None].numpy() - z[:, None].numpy()) / r[:, None].numpy()
        )
        half = np.diff(bounds) / 32
        u = bounds[:, :1] + half * (1 + 2 * np.arange(16)[:, None] + x).ravel()
        phase = NEC2.two_pi * (z[:, None].numpy() + r[:, None].numpy() * np.sinh(u))
        green = half * np.tile(w, 16) * np.exp(-1j * NEC2.two_pi * r[:, None].numpy() * np.cosh(u))
        test = np.stack((np.ones_like(phase), np.cos(phase), np.sin(phase)), axis=-1)
        expected = (green[..., None] * test).sum(1)
        np.testing.assert_allclose(actual.numpy(), expected, rtol=2e-12, atol=2e-12)


class GroundTerms(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = somnec.generate(13, 0.005, 299.8)

    def test_ground_contribution_without_the_direct_term(self):
        for name, ground, refinement, error in ground_controls.controls():
            with self.subTest(name=name, ground=ground):
                self.assertLess(refinement, 1e-11)
                self.assertLess(error, 1e-9)

    def test_translated_parts_of_a_line_can_move_independently(self):
        # Eight identical segments give many repeated image displacements.
        # Move only receiver 0's radius. No other self interaction should
        # inherit its derivative even at equal primal radii.
        text = horizontal(0.24, SOMMERFELD).replace("GW 1 7", "GW 1 8")
        plan = Plan(parse_program(text).executions[0].model, kh=None, ground_table=self.table)
        g = plan.geometry()

        def diagonal(radii):
            image = assembly._ground(plan, replace(g, radius=radii), 12)
            return image[::3, ::3].diagonal().real

        x = g.radius
        step = torch.zeros_like(x)
        step[0] = 1
        inactive = diagonal(x)
        with torch.autograd.forward_ad.dual_level():
            answer = diagonal(torch.autograd.forward_ad.make_dual(x, step))
            primal, tangent = torch.autograd.forward_ad.unpack_dual(answer)
        torch.testing.assert_close(primal, inactive, atol=1e-12, rtol=1e-12)
        self.assertGreater(abs(tangent[0]), 1e-6)
        torch.testing.assert_close(tangent[1:], torch.zeros_like(x[1:]), atol=1e-12, rtol=0)
        active = x.clone().requires_grad_()
        gradient = torch.autograd.grad(diagonal(active)[0], active)[0]
        torch.testing.assert_close(gradient, tangent, rtol=1e-7, atol=1e-9)

    def test_low_radial_on_the_guide_10_soil(self):
        plan = ground_controls.guide()
        ref = radial_reference(plan.sommerfeld.table, 36)
        np.testing.assert_allclose(
            ref, radial_reference(plan.sommerfeld.table, 20), rtol=0, atol=1e-11
        )
        self.assertAlmostEqual(ref[0, 0], 26.46011370 + 83.59059303j, places=7)
        # The independent interpolant uses exact Lagrange weights. The
        # listing's cubic uses 0.1666666667 in place of an exact sixth.
        actual = ground_controls.single_radial(plan, 12)
        np.testing.assert_allclose(actual, ref, rtol=2e-10, atol=1e-10)

    def test_guide_10_monopole_and_radial_interactions(self):
        plan = ground_controls.guide()
        # Both directions at the base, the vertical self term, angled radials,
        # a source spanning a grid boundary and a pair on the Norton branch.
        visits = [(0, 72), (72, 0), (72, 72), (0, 12), (11, 72), (53, 37), (75, 29), (2, 73)]
        ids = np.array([i * plan.n + j for i, j in visits])
        g = plan.geometry()
        expected = guide_reference.Radials(plan, g).correction(ids, 18, 1e-10)
        image = pairs(g, torch.from_numpy(ids), image=True)
        for order, limit in ((12, 2e-8), (24, 2e-9)):
            with self.subTest(order=order):
                actual = soil.sommerfeld(plan, image, order).numpy()
                np.testing.assert_allclose(actual, expected, atol=limit, rtol=0)

    def test_moving_a_stencil_across_a_source_end(self):
        plan = ground_controls.guide()
        ids = np.array([72, 75 * plan.n + 29])

        def measure(step):
            g = guide_reference.moved(plan, step)
            image = pairs(g, torch.from_numpy(ids), image=True)
            return torch.view_as_real(soil.sommerfeld(plan, image)[:, 0, 0])

        def reference(step):
            model = guide_reference.Radials(plan, guide_reference.moved(plan, step))
            return model.correction(ids, 16, 1e-11)[:, 0, 0]

        jac = torch.autograd.functional.jacobian(measure, real([0, 0])).numpy()
        for k, direction in enumerate(torch.eye(2, dtype=torch.float64)):

            def slope(h):
                return (reference(h * direction) - reference(-h * direction)) / (2 * h)

            # Change the height or the common radius, in mm.
            expected = (16 * slope(0.000625) - slope(0.0025)) / 15
            actual = jac[:, 0, k] + 1j * jac[:, 1, k]
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-9)

    def test_soil_recomputed_in_small_blocks_keeps_the_gradient(self):
        text = horizontal(0.46, SOMMERFELD).replace("GW 1 7", "GW 1 23")
        plan = Plan(parse_program(text).executions[0].model, kh=None, ground_table=self.table)
        g = plan.geometry()

        def response(radius):
            image = assembly._ground(plan, replace(g, radius=radius), 12)
            return (image[::3, ::3].real @ velocity).sum()

        # Forward mode evaluates the original integral. Reverse mode recomputes
        # tiles with nonuniform seeds from the same 529 ordered interactions.
        velocity = torch.linspace(0.1, 1.0, plan.n, dtype=torch.float64)
        x = g.radius.clone().requires_grad_()
        y = response(x)
        (grad,) = torch.autograd.grad(y, x)
        value, tangent = torch.func.jvp(response, (g.radius,), (velocity,))
        torch.testing.assert_close(y, value, rtol=1e-12, atol=1e-12)
        torch.testing.assert_close(grad @ velocity, tangent, rtol=1e-8, atol=1e-10)
        self.assertGreater(abs(tangent), 1e-6)

    def test_joint_ground_and_cutoff_derivatives(self):
        for ground in (SCREEN, SOMMERFELD):
            with self.subTest(ground=ground):
                jac, difference, reverse, forward = derivative_controls.check(ground, self.table)
                torch.testing.assert_close(jac, difference, atol=2e-7, rtol=1e-6)
                torch.testing.assert_close(reverse, forward, atol=1e-9, rtol=1e-9)
