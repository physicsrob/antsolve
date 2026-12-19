"""A saved equation belongs to a single method, revision and geometry."""

import pickle
import unittest
from dataclasses import replace
from hashlib import sha256
from unittest.mock import patch

import torch

from necneo import NEC2, Galerkin
from necneo.kernels.extension import Dense
from necneo.solvers.checkpoint import _HEADER
from tests.test_green_jobs import DIPOLE, FEED, READ, SAVE


class SavedIdentity(unittest.TestCase):
    def test_run_rejects_foreign_file_even_with_original_action_labels(self):
        cases = [
            solver.simulate(data, subdivisions=parts)
            for solver, parts, data in (
                (NEC2(), 1, SAVE),
                (NEC2(), 2, SAVE),
                (Galerkin(), 1, SAVE),
                (Galerkin(), (1, 1, 2, 1, 1, 1, 1), SAVE),
                (Galerkin(), 1, SAVE.replace("299.8", "265")),
                (NEC2(), 1, SAVE.replace("299.8", "265")),
            )
        ]
        for i, run in enumerate(cases):
            for j, other in enumerate(cases):
                if i == j:
                    continue
                with (
                    self.subTest(dest=i, source=j),
                    self.assertRaisesRegex(ValueError, "mismatched saved file"),
                ):
                    action = replace(run.saves[0], file=other.saves[0].file)
                    replace(run, actions=(action,))

    def test_stale_equation_revision_rejected_even_with_valid_checksum(self):
        for solver, parts, current, incompatible in (
            (NEC2(), 2, 1, 2),
            (Galerkin(), 1, 3, 1),
            (Galerkin(), 1, 3, 2),
        ):
            with self.subTest(solver=solver.name):
                data = solver.simulate(SAVE, subdivisions=parts).saves[0].file.to_bytes()
                magic, version, *sizes = _HEADER.unpack_from(data)
                self.assertEqual(version, current)
                changed = _HEADER.pack(magic, incompatible, *sizes) + data[_HEADER.size : -32]
                with self.assertRaisesRegex(
                    ValueError, rf"{solver.name} checkpoint version .*rerun WG"
                ):
                    solver.read_green(changed + sha256(changed).digest())

    def test_analytical_preview_keeps_original_bytes_and_restarts_as_galerkin(self):
        solver = Galerkin()
        data = solver.simulate(SAVE).saves[0].file.to_bytes()
        magic, version, size, grid, n = _HEADER.unpack_from(data)
        info = data[_HEADER.size : _HEADER.size + size]
        self.assertIn(b'"solver":"galerkin"', info)
        prior = info.replace(b'"galerkin"', b'"galerkin_edges"')
        body = _HEADER.pack(magic, version, len(prior), grid, n) + prior
        body += data[_HEADER.size + size : -32]
        previous = body + sha256(body).digest()
        saved = solver.read_green(previous)
        self.assertEqual(saved.solver, solver.name)
        self.assertEqual(saved.to_bytes(), previous)
        result = solver.simulate(READ, green=saved).results[0]
        reference = solver.simulate(DIPOLE + FEED + "EN\n").results[0]
        self.assertEqual(result.solver, "galerkin")
        torch.testing.assert_close(result.impedances, reference.impedances)

    def test_labels_cannot_move_without_the_operator(self):
        saved = Galerkin().simulate(SAVE).saves[0].file
        for update in (
            dict(solver="nec2"),
            dict(parts=(2,) * 7),
            dict(model=replace(saved.model, f=270)),
        ):
            with self.subTest(change=update), self.assertRaisesRegex(ValueError, "decoded_factors"):
                replace(saved, **update)

    def test_share_local_factors_and_bytes_but_own_independently_read_files(self):
        for solver, cuts in ((NEC2(), 2), (Galerkin(), 1)):
            built = []
            factor = Dense.factor

            def capture(matrix):
                built.append(factor(matrix))
                return built[-1]

            with (
                self.subTest(solver=solver.name),
                patch.object(Dense, "factor", side_effect=capture),
            ):
                run = solver.simulate(DIPOLE + FEED + "WG\nWG\nEN\n", subdivisions=cuts)
                first, second = run.saves
                self.assertEqual(len(built), 1)
                self.assertIs(first.file, second.file)
                self.assertIs(first.file._factors, built[0])
                data = run.artifacts["NGF2D.NEC"]
                self.assertIs(data, first.file.to_bytes())
                copy = pickle.loads(pickle.dumps(run))
                self.assertIs(copy.artifacts["NGF2D.NEC"], copy.saves[0].file.to_bytes())
                for other in (solver.read_green(data), copy.saves[0].file):
                    self.assertNotEqual(other._factors.lu.data_ptr(), built[0].lu.data_ptr())
                    torch.testing.assert_close(other.matrix(), first.file.matrix())
                    rhs = torch.eye(sum(other.parts), dtype=torch.complex128)
                    torch.testing.assert_close(other.solve(rhs), first.file.solve(rhs))
