"""Offline tests of two native WG/GF codecs and the saved modal solver."""

import math
import struct
import unittest
from dataclasses import replace

import numpy as np
import torch

from antsolve import GroundTable, Model, Patch, Wire
from antsolve.compat import read_green
from antsolve.geometry import endpoints
from antsolve.kernels import Plan
from antsolve.model import RadialScreen
from antsolve.ngf import filename, save_green


def records(data):
    """Read positive, unsplit GNU sequential records with 4-byte length markers."""
    offset = 0
    while offset < len(data):
        n = int.from_bytes(data[offset : offset + 4], "little", signed=True)
        end = offset + 4 + n
        if n <= 0 or end + 4 > len(data) or data[offset : offset + 4] != data[end : end + 4]:
            raise ValueError(f"bad unformatted record at byte {offset}")
        yield data[offset + 4 : end]
        offset = end + 4


def _wire(tag, n, x):
    return Wire(tag, n, (x, 0, 0.1), (x, 0, 0.6), 0.0005)


def _random(*size, seed):
    return torch.randn(*size, generator=torch.Generator().manual_seed(seed), dtype=torch.complex128)


class SavedOperator(unittest.TestCase):
    def test_cannot_relabel_a_factorization_with_a_different_frequency(self):
        model = Model((_wire(1, 2, 0.25),), (), 299.8)
        saved = save_green(model, torch.eye(2, dtype=torch.complex128), dialect="free")
        with self.assertRaisesRegex(ValueError, "decoded_factors"):
            replace(saved, model=replace(saved.model, f=270))

    def test_physical_record_order_and_pivot(self):
        model = Model((_wire(1, 2, 0.25),), (), 299.8)
        a = torch.tensor([[1 + 1j, 3 - 4j], [2 + 2j, 4j]], dtype=torch.complex128)
        # Swap equations, then subtract half the first row from the second.
        lu = np.array([[2 + 2j, 4j], [0.5, 3 - 6j]], dtype="<c16")
        for dialect, size, integer, order, name in (
            ("fixed-bz", 128, "q", "C", "fort.20"),
            ("free", 88, "i", "F", "NGF2D.NEC"),
        ):
            saved = save_green(model, a, dialect=dialect, comments=(" abc", " end"))
            data = saved.to_bytes()
            parts = list(records(data))
            self.assertEqual(filename(dialect), name)
            self.assertEqual(len(parts[0]), size)
            self.assertEqual(struct.unpack_from("<2" + integer, parts[-2]), (2, 2))
            self.assertEqual(parts[-1], lu.tobytes(order=order))
            loaded = read_green(data)
            self.assertEqual(loaded.dialect, dialect)
            self.assertEqual(loaded.comments, (" abc", " end"))
            torch.testing.assert_close(loaded.matrix(), a)
            torch.testing.assert_close(loaded.solve(a), torch.eye(2, dtype=a.dtype))
            with self.assertRaises(ValueError):
                read_green(data, dialect="free" if dialect == "fixed-bz" else "fixed-bz")

    def test_full_modes_and_disk_layouts(self):
        # Arbitrary non-Hermitian blocks force multiple pivot swaps and
        # distinguish A from A.T, A.H and conjugate(A).
        for n, copies, case, reserve in (
            (11, 1, 1, True),
            (44, 1, 1, True),
            (45, 1, 3, True),
            (47, 1, 1, False),
            (81, 1, 3, False),
            (13, 2, 2, True),
            (33, 2, 4, True),
            (47, 2, 5, True),
        ):
            with self.subTest(n=n, copies=copies, reserve=reserve):
                wires = tuple(_wire(i + 1, n, x) for i, x in enumerate((0.25, -0.25)[:copies]))
                model = Model(wires, (), 299.8, symmetry=copies - 1, cell_segments=n)
                first = _random(n, n, seed=1981)
                if copies == 1:
                    matrix = first
                else:
                    second = _random(n, n, seed=1982) * 0.025
                    matrix = torch.cat(
                        [torch.cat(row, 1) for row in ((first, second), (second, first))]
                    )
                saved = save_green(model, matrix, dialect="fixed-bz", reserve=reserve)
                self.assertEqual((saved.case, saved.sections), (case, copies))
                rhs = _random(model.n, 5, seed=1983)
                solution = torch.linalg.solve(matrix, rhs)
                torch.testing.assert_close(saved.solve(rhs), solution, rtol=1e-10, atol=1e-11)
                torch.testing.assert_close(
                    saved.solve(rhs[:, 2]), solution[:, 2], rtol=1e-10, atol=1e-11
                )
                torch.testing.assert_close(saved.matrix(), matrix, rtol=1e-12, atol=1e-12)
                self.assertEqual(read_green(saved.to_bytes()).to_bytes(), saved.to_bytes())

    def test_rotational_phase_mixed_order(self):
        # A cyclic matrix in cell order. Each cell has two wire rows
        # and two surface rows. The public solver puts all wires first.
        theta = 2 * math.pi / 3
        xyz = [(math.cos(i * theta), math.sin(i * theta), 0.0) for i in range(3)]
        wires = tuple(
            Wire(i + 1, 2, (x, y, 0.1), (x, y, 0.6), 0.001) for i, (x, y, _) in enumerate(xyz)
        )
        patches = tuple(Patch(v, (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), 0.25) for v in xyz)
        model = Model(
            wires, (), 149.9, patches=patches, symmetry=-1, cell_segments=2, cell_patches=1
        )
        blocks = _random(3, 4, 4, seed=1984) * 0.02
        blocks[0] += torch.eye(4)
        grouped = torch.cat(
            [torch.cat([blocks[(j - i) % 3] for j in range(3)], 1) for i in range(3)]
        )
        permutation = [0, 1, 4, 5, 8, 9, 2, 3, 6, 7, 10, 11]
        matrix = grouped[permutation][:, permutation]
        for dialect in ("fixed-bz", "free"):
            saved = save_green(model, matrix, dialect=dialect)
            self.assertEqual(saved.model.patches, patches)
            rhs = _random(12, 4, seed=1985).requires_grad_()
            x = saved.solve(rhs)
            torch.testing.assert_close(x, torch.linalg.solve(matrix, rhs), rtol=1e-9, atol=1e-10)
            torch.testing.assert_close(saved.matrix() @ x, rhs, rtol=1e-12, atol=1e-12)
            (grad,) = torch.autograd.grad(x.real.sum(), rhs)
            expected = torch.linalg.solve(saved.matrix().mH, torch.ones_like(rhs))
            torch.testing.assert_close(grad, expected, rtol=1e-11, atol=1e-12)

    def test_ownership_and_input_guards(self):
        model = Model((_wire(1, 3, 0.15),), (), 149.9)
        a = _random(3, 3, seed=2026)
        saved = save_green(model, a, dialect="free")
        a.zero_()
        original = saved.matrix()
        saved.matrix().zero_()
        torch.testing.assert_close(saved.matrix(), original)
        for x in (
            saved.geometry.center,
            saved.geometry.length,
            saved.geometry.radius,
            saved.geometry.direction,
            saved._factors.lu,
            saved._factors.coefficients,
        ):
            with self.assertRaises(ValueError):
                x.setflags(write=True)
        for bad in (torch.ones(4), torch.ones(3, 1, 1), torch.full((3,), float("nan"))):
            with self.assertRaises(ValueError):
                saved.solve(bad)
        with self.assertRaises(ArithmeticError):
            save_green(model, a, dialect="free")
        with self.assertRaises(ValueError):
            save_green(model, torch.eye(4), dialect="free")
        with self.assertRaises(TypeError):
            read_green(bytearray(saved.to_bytes()))
        data = saved.to_bytes()
        for bad in (b"", data[:-1], data + data, bytes(4) + data[4:]):
            with self.assertRaises(ValueError):
                read_green(bad)


class SavedGeometry(unittest.TestCase):
    def test_rejoin_cycle_and_reject_corrupt_link(self):
        p = (0.1, 0.2, 0.3)
        model = Model(
            (
                Wire(1, 3, p, (0.1, -0.2, 0.5), 0.001),
                Wire(4, 5, (0.8, 0.5, 0.14), p, 0.001),
                Wire(9, 4, p, (0.5, 0.2, 0.8), 0.0005),
            ),
            (),
            193.7,
        )
        saved = save_green(model, torch.eye(model.n), dialect="free")
        self.assertEqual(len(saved.segments), model.n)
        self.assertEqual(endpoints(saved.model), endpoints(model))
        self.assertEqual(saved.model.wires[0].a, saved.model.wires[7].b)
        self.assertEqual(saved.model.wires[0].a, saved.model.wires[8].a)
        data = saved.to_bytes()
        start = sum(8 + len(v) for v in list(records(data))[:4]) + 4
        for first in (0, -1, 13, 10001):
            with self.subTest(first=first), self.assertRaises(ValueError):
                read_green(data[:start] + struct.pack("<i", first) + data[start + 4 :])

    def test_ground_connections_and_screen(self):
        wire = Wire(1, 3, (0.0, 0.0, 0.0), (0.0, 0.0, 0.3), 0.001)
        for ge in (0, 1):
            model = Model((wire,), (), 149.9, ground=1, ge=ge)
            saved = save_green(model, torch.eye(3), dialect="fixed-bz")
            self.assertEqual(saved.model.ge, ge)
            self.assertEqual(endpoints(saved.model), endpoints(model))
        screen = RadialScreen(32, 0.3, 0.001)
        model = Model((_wire(1, 3, 0.15),), (), 149.9, ground=0, screen=screen)
        saved = save_green(model, torch.eye(3), dialect="free")
        self.assertEqual(saved.model.screen, screen)
        with self.assertRaises(ValueError):
            save_green(replace(model, ground=1), torch.eye(3), dialect="free")

    def test_embedded_grid_ownership_and_checks(self):
        # Distinct component and axis values make storage order observable.
        table = GroundTable(
            4 - 0.11992j, tuple(_random(a, b, 4, seed=a) for a, b in ((11, 10), (17, 5), (9, 8)))
        )
        model = Model((_wire(1, 3, 0.15),), (), 149.9, ground=2, soil=(4.0, 0.001))
        for dialect in ("fixed-bz", "free"):
            saved = save_green(model, torch.eye(3), dialect=dialect, ground_table=table)
            grid = saved.ground_table
            for expected, actual in zip(table.regions, grid.regions, strict=True):
                torch.testing.assert_close(actual, expected, atol=0, rtol=0)
                actual.zero_()
            torch.testing.assert_close(saved.ground_table.regions[1], table.regions[1])
            with self.assertRaisesRegex(ValueError, "permittivity"):
                save_green(
                    model, torch.eye(3), dialect=dialect, ground_table=replace(table, epsc=8 + 0j)
                )

    def test_normalized_load_and_legacy_labels(self):
        model = Model(
            (_wire(7, 7, 0.15),), (), 149.9, loads=((4, 7, 4, 4, 9.0, 2.5, 0.0),), ek=True
        )
        plan = Plan(model, kh=0.2)
        g = plan.geometry()
        matrix = plan.assemble(g, plan.basis(g))
        labels = ("one", "two", "three", "four", "five", "six", "z" * 80)
        for dialect, width in (("fixed-bz", 78), ("free", 76)):
            saved = save_green(model, matrix, dialect=dialect, comments=labels, kh=0.2)
            self.assertEqual(saved.comments, (*labels[:4], "z" * width))
            self.assertFalse(saved.model.ek)
            self.assertEqual(saved.model.loads, ())
            self.assertEqual(saved.model.sources, ())
            actual = np.array(saved.loading) * saved.geometry.length
            np.testing.assert_allclose(actual, [0, 0, 0, 9 + 2.5j, 0, 0, 0], rtol=1e-13)
