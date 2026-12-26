"""Signed power and observable comparisons on the common diagnostics API."""

import unittest
import warnings
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from antsolve.design import PerfectGround, SeriesLoad, Soil
from antsolve.design import diagnostics as wire_checks
from antsolve.solvers import diagnostics as checks
from tests.fixtures.antennas import _doublet
from tests.test_solver_power_guard import SOIL, dipole


class Observable(unittest.TestCase):
    def test_phasor_difference_and_null_scale(self):
        before = np.array([0, 4 + 3j])
        after = torch.tensor([0, 4 - 3j], dtype=torch.complex128, requires_grad=True)
        diff = checks.change(before, after)
        self.assertEqual(diff.delta.tolist(), [0j, -6j])
        self.assertEqual(diff.max_abs.item(), 6)
        self.assertEqual(diff.relative_to(50).tolist(), [0, 0.12])
        # Equal magnitudes can have the wrong phase for both parities.
        even = checks.symmetry(before, after, parity="even")
        odd = checks.symmetry(before, after, parity="odd")
        self.assertEqual(even.delta[1].item(), -6j)
        self.assertEqual(odd.delta[1].item(), 8)
        self.assertEqual(checks.symmetry(before, -before, parity="odd").max_abs.item(), 0)
        odd.relative_to(4).sum().backward()
        self.assertEqual(after.grad.tolist(), [0j, 0.25 + 0j])

    def test_reciprocity_is_transpose_without_conjugation(self):
        transfer = torch.tensor(1j, dtype=torch.complex128, requires_grad=True)
        symmetric = [[2, transfer], [transfer, 3]]
        hermitian = [[2, transfer], [transfer.conj(), 3]]
        diff = checks.reciprocity([symmetric, hermitian])
        self.assertEqual(diff.delta.shape, (2, 2, 2))
        self.assertEqual(diff.delta[:, 0, 1].tolist(), [0j, 2j])
        self.assertEqual(diff.delta[1, 1, 0].item(), -2j)
        diff.max_abs.backward()
        self.assertEqual(transfer.grad.item(), 2j)
        # A real quantity remains real even with a live scalar in a list.
        x = torch.tensor(5.0, dtype=torch.float64, requires_grad=True)
        checks.change([1], [x]).delta.sum().backward()
        self.assertEqual(x.grad.item(), 1)

    def test_reciprocal_can_still_return_real_power(self):
        # Each short-circuit drive accepts 0.5 W. Opposing drives of
        # 1/sqrt(2) volts give -0.5 W with the real transfer below.
        transfer = torch.tensor(2.0, dtype=torch.float64, requires_grad=True)
        pair = [[1, transfer], [transfer, 1]]
        reactive = [[1, 2j], [2j, 1]]
        self.assertEqual(checks.reciprocity(pair).max_abs.item(), 0)
        g = checks.minimum_conductance_s([pair, reactive])
        torch.testing.assert_close(g, torch.tensor([-1.0, 1.0], dtype=torch.float64))
        g[0].backward()
        self.assertAlmostEqual(transfer.grad.item(), -1)
        self.assertEqual(checks.minimum_conductance_s([[-0.25j]]).item(), 0)
        with self.assertRaisesRegex(ValueError, "square"):
            checks.minimum_conductance_s([1, 2])

    def test_incomparable_samples(self):
        for bad in ([], True, np.inf, 1 + np.nan * 1j, np.ma.masked, [0, False], [[1], [2, 3]]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                checks.change(bad, bad)
        for bad in (False, 0, -1, 1j, np.nan, [3]):
            with self.subTest(scale=bad), self.assertRaises(ValueError):
                checks.change(1, 2).relative_to(bad)
        with self.assertRaisesRegex(ValueError, "shape"):
            checks.change([0], 0)
        with self.assertRaisesRegex(ValueError, "shape"):
            checks.symmetry([1, 2], [[1], [2]], parity="even")
        with self.assertRaisesRegex(ValueError, "parity"):
            checks.symmetry(1, 2, parity=True)
        for bad in (1j, [1, 2], [[1]], [[1, 2, 3], [4, 5, 6]]):
            with self.subTest(matrix=bad), self.assertRaises(ValueError):
                checks.reciprocity(bad)
        with self.assertRaises(ArithmeticError):
            checks.change(-1e308, 1e308)
        with self.assertRaises(ArithmeticError):
            checks.change(0, 1e308).relative_to(1e-30)


class WirePower(unittest.TestCase):
    def test_soil_defaults_cover_the_highest_frequency(self):
        solution = antsolve.design.solve(
            *dipole(0.5, 0.25), frequency_hz=[300e6, 150e6], ground=Soil(13, 0.005)
        )
        air = wire_checks.air_power(solution)
        self.assertGreater(air.minimum_order[0], 24)
        self.assertGreaterEqual(air.orders[1], air.minimum_order.max())
        self.assertEqual(checks.power_balance(solution).orders, air.orders)
        low = wire_checks.air_power(solution, orders=(12, 24))
        self.assertEqual(low.orders, (12, 24))
        self.assertFalse(low.exceeds_bound[0])

    def test_invalid_solid_orders_fail_before_projection(self):
        solution = antsolve.design.solve(*dipole(1), frequency_hz=14.2e6)
        bounds = {"block": (np.zeros(3), np.ones(3))}
        with (
            patch.object(type(solution), "_solid_bounds", return_value=bounds),
            patch.object(type(solution), "far_field") as project,
        ):
            for balance in (wire_checks.power_balance, checks.power_balance):
                for orders in ((1, 12), (12, 129)):
                    with self.assertRaisesRegex(ValueError, "2 through 128"):
                        balance(solution, orders=orders)
            project.assert_not_called()

    def test_known_doublet_excess_uses_fields(self):
        for method, expected in ((antsolve.NEC2(), 1.62066916), (antsolve.DefaultSolver(), 1.0)):
            solution = method.solve(*_doublet(), frequency_hz=7.1e6, max_length_m=2.0)
            with patch.object(type(method), "prepare", side_effect=AssertionError("new solve")):
                power = checks.power_balance(solution)
            self.assertIsInstance(power, checks.PowerBalance)
            self.assertEqual(power.orders, (12, 24))
            self.assertFalse(power.nonpositive_input)
            self.assertEqual(power.ground_w.item(), 0)
            self.assertEqual(power.dissipated_w.item(), 0)
            self.assertLess(power.component_change_w / power.accepted_w, 1e-7)
            self.assertAlmostEqual(
                (power.residual_w / power.accepted_w).item(), expected - 1, delta=1e-7
            )

    def test_live_sweep_over_a_perfect_plane_with_load(self):
        width = torch.tensor(0.25, dtype=torch.float64, requires_grad=True)
        with torch.autograd.forward_ad.dual_level(), torch.device("meta"):
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                )
                half = torch.autograd.forward_ad.make_dual(width, torch.ones_like(width))
            wires, source = dipole(0.3, half)
            resistor = SeriesLoad(source.minus, source.plus, resistance_ohm=12)
            solution = antsolve.design.solve(
                wires,
                source,
                ground=PerfectGround(),
                frequency_hz=[270e6, 285e6],
                loads=(resistor,),
                max_length_m=0.05,
            )
            p = checks.power_balance(solution, orders=(4, np.int8(12)))
            detached = wire_checks.power_balance(solution, orders=p.orders)
            self.assertEqual(p.accepted_w.shape, (2,))
            self.assertTrue((p.dissipated_w > 0).all())
            self.assertTrue((p.ground_w == 0).all())
            for live, fixed in (
                (p.accepted_w, detached.accepted_w),
                (p.radiated_w, detached.far_w),
                (p.dissipated_w, detached.load_loss_w),
                (p.residual_w, detached.residual_w),
                (p.quadrature_change_w, detached.quadrature_change_w),
            ):
                torch.testing.assert_close(live, fixed, rtol=0, atol=0)
                self.assertIsNone(torch.autograd.forward_ad.unpack_dual(fixed).tangent)
                self.assertFalse(fixed.requires_grad)
                self.assertTrue(live.requires_grad)
            rate = torch.autograd.forward_ad.unpack_dual(p.radiated_w).tangent
            self.assertTrue((rate.abs() > 1e-6).all())
            torch.testing.assert_close(p.component_change_w, p.quadrature_change_w.abs())
        (slope,) = torch.autograd.grad(p.radiated_w.sum(), width)
        torch.testing.assert_close(slope, rate.sum(), atol=1e-11, rtol=1e-7)

    def test_soil_only_tests_the_air_bound_and_warns_on_nonpositive_input(self):
        for height, warning in ((0.7, "upward radiation"), (0.6, "nonpositive")):
            with self.assertWarnsRegex(antsolve.AccuracyWarning, warning):
                state = antsolve.design.solve(*dipole(height), frequency_hz=14.2e6, ground=SOIL)
            p = checks.power_balance(state, orders=(24, 48))
            self.assertIsInstance(p, checks.AirPower)
            self.assertFalse(hasattr(p, "residual_w"))
            self.assertGreater(p.excess_w, 0)
            self.assertEqual(p.nonpositive_input.item(), height == 0.6)
            self.assertEqual(p.exceeds_bound.item(), height == 0.7)
            torch.testing.assert_close(
                p.excess_w, wire_checks.air_power(state, orders=p.orders).excess_w
            )
        with self.assertRaisesRegex(ValueError, "orders"):
            checks.power_balance(state, orders=(12, 6))
        with self.assertRaisesRegex(TypeError, "solution"):
            checks.power_balance(p)


if __name__ == "__main__":
    unittest.main()
