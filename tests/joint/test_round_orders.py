"""Section-varying angular order on one continuous circular tube."""

from unittest import TestCase

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole
from antsolve.solvers.joint._system import Operators
from antsolve.solvers.joint.round import Path, restriction

F = 1.8e9


def example(m=2):
    return round_dipole((0, 0, -0.02), (0, 0, 0.02), 0.001, 0.004, arm=3, parts=2, m=m)


def solve(port, **options):
    return DefaultSolver().prepare_surfaces(port, frequency_hz=F, order=8, **options).solve()


class RoundOrders(TestCase):
    def test_columns_keep_whole_orders_and_the_lower_order_at_a_seam(self):
        path = Path((0, 0, 0), (0, 0, 1)).line(0.02, 2).line(0.01, 1).line(0.02, 2)
        tube = path.tube(0.001, m=2)
        self.assertEqual((tube.rings, tube.n), (4, 50))
        keep = restriction(tube, (2, 0, 1))
        self.assertEqual((keep.dtype, keep.shape), (torch.int64, (31,)))
        self.assertEqual(keep.device.type, "cpu")
        # Rings between orders (2,2), (2,0), (0,1) and (1,1), then the
        # panel harmonics without a mean hoop at order 0, then bubbles.
        expected = [*range(5), 5, 10, 15, 16, 17]
        expected += [*range(20, 30), 35, 36, 37, 40, 41, 42, *range(45, 50)]
        np.testing.assert_array_equal(keep, expected)
        self.assertIsNone(restriction(tube, [2, 2, np.int64(2)]))
        for m in (0, 1):
            with self.subTest(uniform=m):
                self.assertEqual(len(restriction(tube, (m,) * 3)), path.tube(0.001, m=m).n)

    def test_index_selection_matches_the_dense_map_with_coupled_bodies(self):
        # Unsymmetric interactions with a passive metal and a dielectric.
        path = Path((0, 0, 0), (0, 0, 1)).line(0.02, 2).line(0.01, 1).line(0.02, 2)
        tube = path.tube(0.001, m=2)
        keep = restriction(tube, (2, 0, 1))
        dense = torch.zeros((tube.n, len(keep)), dtype=torch.complex128)
        dense[keep, torch.arange(len(keep))] = 1
        seed = torch.Generator().manual_seed(5)

        def random(*shape):
            return torch.randn(shape, dtype=torch.complex128, generator=seed)

        sizes = (tube.n, 4, 6)
        ops = Operators(
            tuple(random(n, n) + 4 * n * torch.eye(n) for n in sizes),
            {(i, j): random(sizes[i], sizes[j]) for i in range(3) for j in range(i)},
            solids=1,
        )
        a = ops.diagonal[0]
        chosen = ops.project(keep)
        self.assertTrue(torch.equal(chosen.diagonal[0], a[keep][:, keep]))
        self.assertTrue(torch.equal(chosen.block(0, 2), ops.block(0, 2)[keep]))
        for columns in ((), (2,)):
            with self.subTest(columns=columns):
                rhs = tuple(random(n, *columns) for n in sizes)
                parts, incident, residual = ops.solve(rhs, keep)
                expected = ops.solve(rhs, dense)
                self.assertLess(residual, 1e-12)
                self.assertEqual(parts[0].shape, rhs[0].shape)
                self.assertEqual(int(parts[0].count_nonzero()), len(keep) * (columns or (1,))[0])
                for x, y in zip((*parts, incident), (*expected[0], expected[1]), strict=True):
                    torch.testing.assert_close(x, y, rtol=1e-12, atol=1e-14)

    def test_order_zero_matches_native_axial_tube(self):
        native = solve(example(0))
        low = solve(example(), modes=(0, 0, 0))
        torch.testing.assert_close(low.impedance, native.impedance, rtol=1e-5, atol=0)
        tube = low.currents[0].surface
        j = low.currents[0].j
        self.assertEqual(j.shape, (tube.n,))
        axial = torch.cat((j[: tube.rings * 5 : 5], j[-tube.panels :]))
        torch.testing.assert_close(axial, native.currents[0].j, rtol=1e-5, atol=1e-9)
        self.assertEqual(int(j.count_nonzero()), tube.rings + tube.panels)

    def test_straight_tube_is_independent_of_the_order_profile(self):
        # Angular orders decouple on an isolated straight tube.
        full = solve(example())
        same = solve(example(), modes=(2, 2, 2))
        self.assertTrue(torch.equal(same.currents[0].j, full.currents[0].j))
        mixed = solve(example(), modes=(2, 0, 1))
        torch.testing.assert_close(mixed.impedance, full.impedance, rtol=1e-6, atol=0)
        torch.testing.assert_close(
            mixed.radiated_power(order=8), mixed.accepted_power, rtol=1e-5, atol=1e-13
        )

    def test_invalid_orders(self):
        port = example()
        for orders in [(2, 2), (2, 2, 2, 2), (2, 3, 2), (2, -1, 2), (2, 1.0, 2), (2, True, 2), 2]:
            with self.subTest(orders=orders), self.assertRaises(ValueError):
                restriction(port.surface, orders)
            with self.subTest(modes=orders), self.assertRaises(ValueError):
                DefaultSolver().prepare_surfaces(port, frequency_hz=F, order=8, modes=orders)
