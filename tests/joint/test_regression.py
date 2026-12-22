"""The surface reference is opt-in and checks dense memory before use."""

import unittest
from unittest.mock import patch

import numpy as np

from antsolve import DefaultSolver, NEC2, simulate
from antsolve.solvers.joint import budget


class DenseMemory(unittest.TestCase):
    def test_two_independent_limits(self):
        n = 215
        single = 16 * n**2
        peak = budget.guard(n)
        self.assertGreater(peak, single)
        self.assertEqual(budget.guard(n, max_matrix_bytes=single, limit_bytes=peak), peak)
        with self.assertRaisesRegex(ValueError, f"{single} bytes.*max_matrix_bytes={single - 1}"):
            budget.guard(n, max_matrix_bytes=single - 1, limit_bytes=peak)
        with self.assertRaisesRegex(ValueError, f"{peak} bytes.*limit_bytes={peak - 1}"):
            budget.guard(n, max_matrix_bytes=single, limit_bytes=peak - 1)

    def test_gradient_and_quadrature_workspace(self):
        n = 600
        forward = budget.guard(n)
        with self.assertRaisesRegex(ValueError, "with gradients"):
            budget.guard(n, limit_bytes=forward, gradients=True)
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            budget.guard(n, limit_bytes=forward, order=24)
        # Allow for three collapsed triangle rules when all sides are equal.
        self.assertGreaterEqual(budget.guard(n, order=24) - forward, n * 3 * 32 * (24**2 - 12**2))
        self.assertGreaterEqual(budget.guard(n, gradients=True) - forward, 3 * 16 * n**2)

    def test_accounting_does_not_wrap_numpy_integers(self):
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            budget.guard(np.int64(2**32))
        n = np.int32(5000)
        self.assertIsInstance(budget.guard(n, gradients=True), int)
        with self.assertRaisesRegex(ValueError, "gradients"):
            budget.guard(6000, gradients=True)

    def test_many_tiny_sheets_count_each_pair_before_assembly(self):
        # A 2,000 by 2,000 dense coefficient matrix is small compared with
        # the object metadata of almost two million single-edge pairs.
        n = 2000
        self.assertLess(budget.guard(n, bodies=1), budget.DEFAULT_LIMIT_BYTES)
        with self.assertRaisesRegex(ValueError, "2000 bodies.*limit_bytes"):
            budget.guard(n, bodies=np.int32(n))
        with self.assertRaisesRegex(ValueError, "bodies"):
            budget.guard(n, bodies=n + 1)
        for gradients in (False, True):
            single = budget.guard(n, gradients=gradients)
            pair = budget.guard(n, bodies=2, gradients=gradients)
            triple = budget.guard(n, bodies=3, gradients=gradients)
            self.assertGreater(pair, single)
            self.assertEqual(triple - single, 3 * (pair - single))

    def test_invalid_values(self):
        for name in ("unknowns", "limit_bytes", "order", "max_matrix_bytes", "bodies"):
            for value in (0, -1, False, 1.5):
                with self.subTest(name=name, value=value), self.assertRaisesRegex(ValueError, name):
                    budget.guard(**{"unknowns": 50, name: value})
        with self.assertRaisesRegex(ValueError, "limit_bytes"):
            budget.guard(1, limit_bytes=None)
        with self.assertRaisesRegex(ValueError, "gradients"):
            budget.guard(1, gradients="false")


class ExistingWireSolvers(unittest.TestCase):
    def test_wire_decks_do_not_invoke_a_surface_compiler(self):
        deck = """CE Dipole
GW 1 21 0 0 -.25 0 0 .25 .001
GE
FR 0 1 0 0 299.792458
EX 0 1 11 0 1 0
XQ
EN
"""
        with patch("subprocess.run", side_effect=AssertionError("unexpected compiler")):
            for run, name, expected in (
                (simulate, "default", 85.0002 + 49.3462j),
                (DefaultSolver().simulate, "default", 85.0002 + 49.3462j),
                (NEC2().simulate, "nec2", 84.8163 + 48.0086j),
            ):
                with self.subTest(method=name):
                    (answer,) = run(deck).results
                    self.assertEqual(answer.solver, name)
                    self.assertLess(abs(answer.impedances[0] - expected), 0.0001)


if __name__ == "__main__":
    unittest.main()
