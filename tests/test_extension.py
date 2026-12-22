"""Check the saved block solve against fresh unmodified physical systems."""

from dataclasses import replace
import unittest

import torch

from antsolve import Model, Wire
from antsolve.kernels import Plan
from antsolve.kernels.extension import Blocks, Partition


class RecordedFactor:
    def __init__(self, matrix):
        self.factors = torch.linalg.lu_factor(matrix)
        self.calls = []

    def solve(self, rhs):
        self.calls.append(tuple(rhs.shape))
        return torch.linalg.lu_solve(*self.factors, rhs)


class ExtensionTests(unittest.TestCase):
    def test_changed_endpoint_and_disjoint_wire(self):
        point = (0, 0, 0.3)
        for ground, ek in [(-1, False), (0, True), (1, False), (2, True)]:
            for connected in (True, False):
                with self.subTest(ground=ground, connected=connected):
                    old = Model(
                        (
                            Wire(1, 5, point, (0.1, 0.25, 0.35), 0.001),
                            Wire(2, 5, (0.28, -0.05, 0.31), point, 0.001),
                        ),
                        (),
                        134,
                        ground,
                        ((4, 2, 2, 2, 42, 3, 0),),
                        ek,
                    )
                    new = replace(
                        old,
                        wires=old.wires
                        + (Wire(3, 7, point if connected else (0, 0, 0.56), (0, 0, 0.96), 0.001),),
                    )
                    full = Plan(new)
                    g = full.geometry()
                    basis = full.basis(g)
                    base = Plan(old)
                    f = base.geometry()
                    saved = RecordedFactor(base.assemble(f, base.basis(f)))
                    part = Partition.from_plan(full, new, old)
                    self.assertEqual(part.replaced, (0, 9) if connected else ())
                    matrix = full.assemble(g, basis)
                    dense = Blocks.from_matrix(part, matrix)
                    compact = Blocks.wires(part, full, g, basis, full.model_loads(g), tile=4)
                    for key in ("b", "c", "d"):
                        torch.testing.assert_close(
                            getattr(compact, key), getattr(dense, key), rtol=2e-12, atol=1e-11
                        )
                    factor = compact.factor(saved)
                    # Include drives both on the saved wires and on the new one.
                    rhs = torch.eye(new.n, dtype=torch.complex128)[:, [0, 3, 9, 13]]
                    expected = torch.linalg.solve(matrix, rhs)
                    torch.testing.assert_close(factor.solve(rhs), expected, rtol=1e-10, atol=1e-12)
                    torch.testing.assert_close(
                        factor.solve(rhs[:, 2]), expected[:, 2], rtol=1e-10, atol=1e-12
                    )
                    self.assertEqual(saved.calls, [(10, part.size), (10, 4), (10, 1)])

    def test_new_wires_precede_old_patches(self):
        rng = torch.Generator().manual_seed(77)
        indices = Partition((0, 1, 5, 6), (2, 3, 4, 7, 8), (1,))
        a = torch.randn((9, 9), dtype=torch.complex128, generator=rng)
        a += 3 * torch.eye(9)
        old = a[list(indices.old)][:, list(indices.old)]
        old[:, 1] += 0.02j
        saved = RecordedFactor(old)
        factors = Blocks.from_matrix(indices, a).factor(saved)
        x = torch.randn((9, 2), dtype=a.dtype, generator=rng)
        torch.testing.assert_close(factors.solve(a @ x), x)
        with self.assertRaises(ValueError):
            factors.solve(torch.ones(5, dtype=a.dtype))
