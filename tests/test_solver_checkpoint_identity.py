"""A saved equation belongs to a single method, revision and geometry."""

import pickle
import unittest
from dataclasses import replace
from hashlib import sha256
from unittest.mock import patch

import torch

from antsolve import NEC2, DefaultSolver, Galerkin
from antsolve.kernels.extension import Dense
from antsolve.solvers.checkpoint import _HEADER
from tests.fixtures.ngf import DIPOLE, FEED, READ, SAVE


class SavedIdentity(unittest.TestCase):
    def test_pre_rename_saves_keep_their_bytes_and_solver_checks(self):
        for method, parts in ((DefaultSolver(), 1), (NEC2(), 2)):
            with self.subTest(solver=method.name):
                run = method.simulate(SAVE, subdivisions=parts)
                data = run.saves[0].file.to_bytes()
                magic, version, size, grid, n = _HEADER.unpack_from(data)
                self.assertEqual(magic, b"ANTSOLVE")
                end = _HEADER.size + size
                info = data[_HEADER.size : end].replace(b'"solver":"default"', b'"solver":"modern"')
                body = _HEADER.pack(b"NECNEOLU", version, len(info), grid, n) + info + data[end:-32]
                previous = body + sha256(body).digest()
                saved = method.read_green(previous)
                self.assertEqual(saved.solver, method.name)
                self.assertEqual(saved.to_bytes(), previous)
                (resumed,) = method.simulate(READ, green=saved, subdivisions=parts).results
                (direct,) = method.simulate(DIPOLE + FEED + "EN\n", subdivisions=parts).results
                self.assertAlmostEqual(resumed.impedances[0], direct.impedances[0])
                other = NEC2() if method.name == "default" else DefaultSolver()
                with self.assertRaisesRegex(ValueError, "cannot import"):
                    other.read_green(previous)
                with self.assertRaisesRegex(ValueError, "checksum"):
                    method.read_green(previous[:-1] + bytes([previous[-1] ^ 1]))

    def test_run_rejects_foreign_file_even_with_original_action_labels(self):
        cases = [
            solver.simulate(data, subdivisions=parts)
            for solver, parts, data in (
                (NEC2(), 1, SAVE),
                (NEC2(), 2, SAVE),
                (Galerkin(), 1, SAVE),
                (NEC2(), 2, SAVE.replace("WG", "KH 0 0 0 0 .2\nWG")),
                (Galerkin(), 1, SAVE.replace("WG", "KH 0 0 0 0 1\nWG")),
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
            (Galerkin(), 1, 4, 1),
            (Galerkin(), 1, 4, 2),
            (Galerkin(), 1, 4, 3),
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

    def test_ground_checkpoint_tracks_the_interaction_used_for_the_saved_wires(self):
        body = """CE Low dipole and skew passive element
GW 1 5 -.25 0 .05 .25 0 .05 .001
GW 2 4 .06 .02 .07 .18 .12 .1 .001
GE
FR 0 1 0 0 300
"""
        soil = "GN 2 0 0 0 13 .005\n"
        drive = "EX 0 1 3 0 1\nXQ\nEN\n"
        solver = Galerkin()
        for controls, revision in (
            (soil, 5),
            (soil + "KH 0 0 0 0 .5\n", 4),
            ("GN 0 0 0 0 13 .005\n", 4),
        ):
            with self.subTest(controls=controls):
                run = solver.simulate(body + controls + "WG\n" + drive)
                data = run.saves[0].file.to_bytes()
                magic, version, *sizes = _HEADER.unpack_from(data)
                self.assertEqual(version, revision)
                saved = solver.read_green(data)
                restart = solver.simulate("CE\nGF\nGE\n" + drive, green=saved)
                self.assertAlmostEqual(
                    run.results[0].impedances[0], restart.results[0].impedances[0]
                )
                # Different equations can have exactly the same LU dimensions.
                altered = _HEADER.pack(magic, 4 if version == 5 else 5, *sizes)
                altered += data[_HEADER.size : -32]
                with self.assertRaisesRegex(
                    ValueError, "incompatible default checkpoint .*rerun WG"
                ):
                    solver.read_green(altered + sha256(altered).digest())

    def test_retired_analytical_preview_requires_new_wire_equation(self):
        solver = Galerkin()
        data = solver.simulate(SAVE).saves[0].file.to_bytes()
        magic, version, size, grid, n = _HEADER.unpack_from(data)
        info = data[_HEADER.size : _HEADER.size + size]
        self.assertIn(b'"solver":"default"', info)
        prior = info.replace(b'"default"', b'"galerkin_edges"')
        body = _HEADER.pack(magic, 3, len(prior), grid, n) + prior
        body += data[_HEADER.size + size : -32]
        previous = body + sha256(body).digest()
        with self.assertRaisesRegex(ValueError, "galerkin_edges checkpoint version 3, rerun WG"):
            solver.read_green(previous)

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
                    rhs = torch.eye(len(other.matrix()), dtype=torch.complex128)
                    torch.testing.assert_close(other.solve(rhs), first.file.solve(rhs))
