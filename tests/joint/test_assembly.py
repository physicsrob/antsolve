"""Multi-body algebra and guards, independent of the integration kernels."""

import unittest

import torch

from antsolve.solvers.joint import budget
from antsolve.solvers.joint._system import Operators


class Assembly(unittest.TestCase):
    def test_two_media_all_rhs_and_incidence(self):
        # Manufacture a reciprocal system in a basis scaled by M / eta.
        g = torch.Generator().manual_seed(811)
        z = torch.randn(8, 8, dtype=torch.complex128, generator=g)
        sign = torch.tensor([1, 1, 1, -1, 1, 1, -1, -1], dtype=torch.float64)
        full = sign[:, None] * (z + z.T + 12 * torch.eye(8))
        bodies = [slice(0, 2), slice(2, 4), slice(4, 8)]
        diag = tuple(full[b, b] for b in bodies)
        lower = {(i, j): full[b, c] for i, b in enumerate(bodies) for j, c in enumerate(bodies[:i])}
        ops = Operators(diag, lower, 2)
        torch.testing.assert_close(ops.matrix(), full)
        rhs = torch.randn(8, 3, dtype=z.dtype, generator=g)
        parts, incident, residual = ops.solve(rhs.split([2, 2, 4]))
        expected = torch.linalg.solve(full, rhs)
        torch.testing.assert_close(torch.cat(parts), expected)
        torch.testing.assert_close(incident, torch.block_diag(*diag[1:]) @ expected[2:])
        self.assertLess(residual, 1e-13)
        # Discard one edge and retain the full, external current convention.
        lift = torch.tensor([[1.0], [-0.4]], dtype=z.dtype)
        p = torch.block_diag(lift, torch.eye(6, dtype=z.dtype))
        parts, incident, _ = ops.solve(rhs.split([2, 2, 4]), lift)
        actual = torch.cat(parts)
        torch.testing.assert_close(actual, p @ torch.linalg.solve(p.T @ full @ p, p.T @ rhs))
        torch.testing.assert_close(incident, torch.block_diag(*diag[1:]) @ actual[2:])

    def test_preflight_ports(self):
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            budget.guard(4, ports=50000)
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            budget.guard(3, ports=8, max_matrix_bytes=16 * 7**2)
        with self.assertRaisesRegex(ValueError, "ports"):
            budget.guard(1, ports=0)
        self.assertGreater(budget.guard(10, ports=3), budget.guard(10, ports=1))
