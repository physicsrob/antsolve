"""Check the signs and coupled lift without triangle quadrature."""

import unittest

import torch

from antsolve.solvers.joint._system import Operators
from .fixtures import two_blocks


class System(unittest.TestCase):
    def test_reaction_is_symmetric_without_conjugation(self):
        x = torch.tensor(0.25, dtype=torch.float64, requires_grad=True)
        a, b, c, drive = two_blocks(x)
        ops = Operators((a, b), {(1, 0): c}, False)
        (i, j), incident, residual = ops.solve(drive.split(1))
        z = (a - c**2 / b).squeeze(0)
        torch.testing.assert_close(1 / i, z)
        torch.testing.assert_close(j, -i * (c / b).flatten())
        self.assertIsNone(incident)
        self.assertLess(residual, 1e-14)
        (grad,) = torch.autograd.grad((1 / i).imag.sum(), x)
        torch.testing.assert_close(grad, (2 * c**2 / b).imag.squeeze())

    def test_magnetic_reversal_drive_and_projection(self):
        d = torch.complex128
        a = torch.tensor([[4.0, 0.1j], [0.1j, 2.0]], dtype=d)
        b = torch.tensor([[2.0, 1j], [-1j, 3.0]], dtype=d)
        x = torch.tensor([[0.75, 0.4j], [0.5j, -0.6]], dtype=d)
        ops = Operators((a, b), {(1, 0): x}, True)
        sign = torch.diag(torch.tensor([1, 1, 1, -1], dtype=d))
        matrix = ops.matrix()
        torch.testing.assert_close(sign @ matrix, (sign @ matrix).T)
        metal = torch.tensor([1.0, -0.2], dtype=d)
        solid = torch.tensor([0.1j, 0.2], dtype=d)
        lift = torch.tensor([[1.0], [0.5]], dtype=d)
        (i, j), incident, residual = ops.solve((metal, solid), lift)
        p = torch.block_diag(lift, torch.eye(2, dtype=d))
        expected = p @ torch.linalg.solve(p.T @ matrix @ p, p.T @ torch.cat((metal, solid)))
        torch.testing.assert_close(torch.cat((i, j)), expected)
        torch.testing.assert_close(incident, solid - x @ i)
        torch.testing.assert_close(incident, b @ j)
        self.assertLess(residual, 1e-14)

    def test_projection_cannot_discard_drive(self):
        ops = Operators((torch.eye(2),), {}, False)
        with self.assertRaisesRegex(ValueError, "projection"):
            ops.solve((torch.tensor([1.0, 0.0]),), torch.tensor([[0.0], [1.0]]))
