"""Bounds and differentiation of simultaneous peak-voltage excitations."""

import unittest
import warnings
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, budget, cube, sheet
from antsolve.solvers.joint._system import Operators


def system(*, max_matrix_bytes=None, **kwargs):
    # One shared edge per body. Two ports keep the matrix tiny.
    ports = tuple(Port(sheet((x, 0, 0), 0.1, 1), [[0, 0, 10]] * 2) for x in (0.0, 0.08))
    return DefaultSolver(max_matrix_bytes=max_matrix_bytes).prepare_surfaces(
        ports, frequency_hz=300e6, order=4, mutual_order=5, **kwargs
    )


class NoCopy(torch.Tensor):
    """Represent an expanded input without actually requesting a large allocation."""

    def to(self, *args, **kwargs):
        raise AssertionError("copied the expanded view before checking its shape and budget")


def view(*shape, live=False):
    return (
        torch.ones((), dtype=torch.float64, requires_grad=live).expand(*shape).as_subclass(NoCopy)
    )


class Preflight(unittest.TestCase):
    def test_check_columns_before_materializing_views(self):
        model = system(max_matrix_bytes=16 * 2**2)
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            model.solve_drives(view(4, 2))
        array = np.broadcast_to(1.0, (4, 2))
        with (
            patch("torch.tensor", side_effect=AssertionError("copied broadcast input")),
            self.assertRaisesRegex(ValueError, "max_matrix_bytes"),
        ):
            model.solve_drives(array)
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            model.solve_drives([view(2)] * 4)

    def test_live_views_use_gradient_budget_before_conversion(self):
        # An ordinary four-column solve fits exactly. A live one does not.
        cap = budget.guard(2, bodies=2, ports=2, columns=4, order=5)
        model = system(limit_bytes=cap)
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            model.solve_drives(view(4, 2, live=True))
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            model.solve_drives([view(2, live=True)] * 4)

    def test_no_grad_allows_primal_but_still_budgets_forward_tangents(self):
        cap = budget.guard(2, bodies=2, ports=2, columns=4, order=5)
        model = system(limit_bytes=cap)
        v = torch.ones((4, 2), dtype=torch.float64, requires_grad=True)
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            model.solve_drives(v)
        # A manufactured two-by-two identity avoids integration in a budget test.
        with (
            torch.no_grad(),
            patch("antsolve.solvers.joint.metal.matrix", return_value=np.eye(1, dtype=complex)),
            patch("antsolve.solvers.joint.coupling.mutual", return_value=np.zeros((1, 1), complex)),
        ):
            result = model.solve_drives(v)
            self.assertEqual(len(result), 4)
            self.assertFalse(result[0].current.requires_grad)
            with torch.autograd.forward_ad.dual_level():
                dual = torch.autograd.forward_ad.make_dual(v.detach(), torch.ones_like(v))
                with self.assertRaisesRegex(ValueError, "limit_bytes"):
                    model.solve_drives(dual)

    def test_shape_before_copy(self):
        model = system()
        dielectric = system(solid=cube((0.2, 0, 0), 0.02, 1))
        for method, options in (
            (model.solve_drives, dict(voltages=view(4, 3))),
            (model.solve, dict(voltage=view(3))),
            (model.admittance_matrix, dict(shifts=view(3, 3))),
            (model.admittance_matrix, dict(shifts=[(0, 0, 0), view(4)])),
            (dielectric.admittance_matrix, dict(epsilon_r=view(3))),
        ):
            with self.subTest(parameter=next(iter(options))), self.assertRaises(ValueError):
                method(**options)

    def test_invalid_tensor_kinds(self):
        model = system()
        for value in (torch.empty((1, 2), device="meta"), torch.ones(1, 2).to_sparse()):
            with self.assertRaises(ValueError):
                model.solve_drives(value)

    def test_quantized_input(self):
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="torch.quantize_per_tensor.*")
            try:
                v = torch.quantize_per_tensor(torch.ones(1, 2), 0.1, 0, torch.qint8)
            except NotImplementedError:
                self.skipTest("quantized CPU tensors unavailable")
        with self.assertRaises(ValueError):
            system().solve_drives(v)


class ColumnResults(unittest.TestCase):
    def test_expanded_batch_preserves_snapshot_and_gradient(self):
        model = system()
        y = model.admittance_matrix()
        base = torch.tensor([1.0, 0.4j], dtype=y.dtype, requires_grad=True)
        expected = base.detach().clone()
        responses = model.solve_drives(base.expand(3, -1))
        with torch.no_grad():
            base.zero_()
        for result in responses:
            torch.testing.assert_close(result.voltage, expected)
            torch.testing.assert_close(result.current, y @ expected)
        sum(result.accepted_power for result in responses).backward()
        torch.testing.assert_close(base.grad, 3 * (y + y.mH) @ expected / 2, rtol=1e-10, atol=1e-14)

    def test_residual_independent_of_drive_scale(self):
        ops = Operators((torch.eye(2, dtype=torch.complex128),), {}, 0)
        # Give the smallest column the largest error. Unscaled Euclidean
        # norms would square the powers of two out of floating-point range.
        v = torch.tensor([[1, 2.0**-800, 2.0**800]] * 2, dtype=torch.complex128)
        error = 2.0**-38
        approximate = v.clone()
        approximate[:, 1] *= 1 + error
        with patch("torch.linalg.solve", return_value=approximate):
            _, _, residual = ops.solve((v,))
        self.assertAlmostEqual(residual / error, 1.0, places=12)

    def test_nonfinite_work(self):
        tx = system().solve(voltage=(1e157, 0))
        self.assertTrue(torch.isfinite(tx.current).all())
        with self.assertRaises(ArithmeticError):
            _ = tx.accepted_power
