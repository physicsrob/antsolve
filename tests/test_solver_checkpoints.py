"""WG/GF through both entry points, load selectors, contacts and solver identity."""

from hashlib import sha256
from io import BytesIO
import pickle
import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility import frozen, patch_join
import necneo
from necneo.files import write_outputs
from necneo.kernels.extension import Dense
from necneo.ngf import filename
from experiments.solvers import Galerkin, NEC2
from experiments.solvers.checkpoint import _HEADER
from experiments.solvers.kernels import Collocation, Integrated
from experiments.solvers.replay import _SharedNEC2, _untimed
from tests.test_green_jobs import DIPOLE, FEED, READ, SAVE, splice


def _assert_same(a, b):
    np.testing.assert_allclose(a.impedances, b.impedances, rtol=2e-8, atol=1e-10)
    for field in ("currents", "charge", "accepted", "loss", "network_loss"):
        np.testing.assert_allclose(
            getattr(a.solution, field), getattr(b.solution, field), rtol=2e-8, atol=1e-15
        )
    for obs, ref in zip(a.observations, b.observations, strict=True):
        np.testing.assert_array_equal(obs.points, ref.points)
        np.testing.assert_allclose(obs.values, ref.values, rtol=2e-8, atol=1e-13)


class Checkpoints(unittest.TestCase):
    def test_round_trip_reuses_factors_without_a_matrix_fill(self):
        options = "EK\nKH 0 0 0 0 .15\nLD 5 1 0 0 5.8e7\nLD 2 1 3 4 10 2e-8\n"
        drive = FEED + "NE 0 2 1 1 .04 .06 .11 .03\nRP 0 6 1 0 5 10 12\nEN\n"
        for method, cuts, implementation in [
            (Galerkin(), 1, Integrated),
            (Galerkin(), (1, 2, 1, 3, 1, 2, 1), Integrated),
            (NEC2(), 2, Collocation),
        ]:
            with self.subTest(solver=method.name, cuts=cuts):
                write = method.simulate(DIPOLE + options + "WG\nEN\n", subdivisions=cuts)
                self.assertEqual(write.results, ())
                self.assertIn("CHECKPOINT", write.listing)
                data = write.artifacts["NGF2D.NEC"]
                item = method.read_green(data, dialect="free")
                self.assertFalse(item.native)
                self.assertEqual(item.solver, method.name)
                self.assertTrue(item.model.ek)
                self.assertEqual(item.cutoff, 0.15)
                self.assertEqual(item.to_bytes(), data)
                self.assertFalse(item.geometry.center.flags.writeable)
                dim = sum(item.parts)
                self.assertEqual(item.matrix().shape, (dim, dim))
                rhs = torch.eye(dim, dtype=torch.complex128)[:, :3]
                torch.testing.assert_close(
                    item.matrix() @ item.solve(rhs), rhs, rtol=1e-9, atol=1e-10
                )
                # The copied run reconstructs factors from its immutable checkpoint.
                copied = pickle.loads(pickle.dumps(write))
                self.assertEqual(copied.saves[0].file.to_bytes(), data)
                fresh = method.simulate(DIPOLE + options + drive, subdivisions=cuts)
                with (
                    patch.object(implementation, "_assemble", side_effect=AssertionError),
                    patch.object(Dense, "factor", side_effect=AssertionError),
                ):
                    restored = method.simulate(
                        "CE Restart\nGF 1\nGE\n" + drive, green=item, subdivisions=cuts
                    )
                self.assertIn("COORDINATES OF SEGMENT ENDS", restored.listing)
                self.assertIs(restored.results[0].solution, restored.results[-1].solution)
                for a, b in zip(restored.results, fresh.results, strict=True):
                    self.assertEqual(a.solution.factor_seconds, 0.0)
                    _assert_same(a, b)

    def test_first_save_and_late_save_share_the_actual_factorization(self):
        for method, k in ((Galerkin(), 1), (NEC2(), 2)):
            with patch.object(Dense, "factor", wraps=Dense.factor) as build:
                run = method.simulate(
                    DIPOLE + "WG\n" + FEED + "WG\nNE 0 1 1 1 .04 .2 .1\nNX\n" + READ, subdivisions=k
                )
            self.assertEqual(build.call_count, 1)
            self.assertEqual(len(run.saves), 2)
            self.assertIs(run.saves[0].file, run.saves[1].file)
            self.assertIs(run.results[0].solution, run.results[1].solution)
            _assert_same(run.results[0], run.results[2])
            self.assertIsNot(run.results[0].solution, run.results[2].solution)
            self.assertEqual(run.saves[1].factor_seconds, 0)
            self.assertEqual(run.saves[0].file.to_bytes(), run.artifacts["NGF2D.NEC"])
            self.assertIn("CHECKPOINT", run.render(layout="nec1981"))

    def test_added_wires_with_loads_and_networks_match_a_fresh_solve(self):
        for dialect in ("free", "fixed-bz"):
            for method, k in ((Galerkin(), 1), (Galerkin(), 2), (NEC2(), 2)):
                for loaded in (False, True):
                    opts = dict(dialect=dialect, subdivisions=k)
                    writer = frozen.writer(loaded)
                    run = method.simulate(writer, **opts)
                    saved = method.read_green(run.artifacts[filename(dialect)], dialect=dialect)
                    for name, (has_load, _, _) in frozen.CASES.items():
                        if name == "global" or loaded != has_load:
                            continue
                        with self.subTest(method=method.name, k=k, name=name, dialect=dialect):
                            more = frozen.deck(name)
                            separate = method.simulate(more, green=saved, **opts).results[0]
                            joined = method.simulate(splice(writer, more), **opts).results[0]
                            direct = method.simulate(frozen.deck(name, True), **opts).results[0]
                            self.assertEqual(separate.added_unknowns, 7)
                            _assert_same(separate, direct)
                            _assert_same(joined, direct)

    def test_deleted_patch_keeps_original_id_and_zero_current(self):
        for method, k in ((Galerkin(), 1), (Galerkin(), 2), (NEC2(), 2)):
            opts = dict(subdivisions=k)
            saved = method.simulate(patch_join.WRITER, **opts).saves[0].file
            self.assertEqual(saved.parts, ())
            for name in patch_join.CASES:
                with self.subTest(solver=method.name, cuts=k, name=name):
                    via = method.simulate(patch_join.deck(name), green=saved, **opts)
                    a = via.results[0]
                    b = method.simulate(patch_join.deck(name, True), **opts).results[0]
                    _assert_same(a, b)
                    index = {
                        p.center: j
                        for p, j in zip(
                            a.execution.model.patches, a.solution.patch_currents, strict=True
                        )
                    }
                    if name != "gap":
                        np.testing.assert_array_equal(a.solution.patch_currents[1], 0)
                        self.assertIn("**********", via.listing)
                    for p, j in zip(
                        b.execution.model.patches, b.solution.patch_currents, strict=True
                    ):
                        np.testing.assert_allclose(index[p.center], j, atol=2e-11)

    def test_native_file_stays_native_on_the_original_cuts(self):
        for dialect in ("free", "fixed-bz"):
            for name in ("bare", "nt_loaded", "tl_loaded"):
                source = splice(frozen.writer(frozen.CASES[name][0]), frozen.deck(name))
                base = necneo.simulate(source, dialect=dialect)
                actual = _SharedNEC2().simulate(source, dialect=dialect)
                self.assertTrue(actual.saves[0].file.native)
                self.assertEqual(_untimed(actual.listing), _untimed(base.listing))
                self.assertEqual(actual.artifacts, base.artifacts)

    def test_incompatible_solver_controls_and_corruption_fail_before_work(self):
        method = Galerkin()
        file = method.simulate(SAVE).saves[0].file
        data = file.to_bytes()
        with patch.object(Galerkin, "prepare", side_effect=AssertionError):
            with self.assertRaisesRegex(necneo.Unsupported, "saved mesh"):
                method.simulate(READ, green=file, subdivisions=2)
            for control in ("EK", "KH 0 0 0 0 1"):
                with self.assertRaisesRegex(necneo.Unsupported, "EK or KH"):
                    method.simulate(READ.replace(FEED, control + "\n" + FEED), green=file)
        with self.assertRaisesRegex(ValueError, "cannot import"):
            NEC2().read_green(data)
        with self.assertRaisesRegex(ValueError, "dialect"):
            method.read_green(data, dialect="fixed-bz")
        with self.assertRaises(ValueError):
            necneo.read_green(data)
        for malformed in (data[:-1], data + b"x", data[:100], data[:80] + b"x" + data[81:]):
            with self.assertRaises(ValueError):
                method.read_green(malformed)
        header, version, size, grid, n = _HEADER.unpack_from(data)
        offset = _HEADER.size + size + grid
        for i, bad in (
            (offset, b"\x00" * 4),
            (offset + 4 * n, np.array([np.nan], dtype="<c16").tobytes()),
        ):
            altered = data[:i] + bad + data[i + len(bad) : -32]
            with self.assertRaisesRegex(ValueError, "factors"):
                method.read_green(altered + sha256(altered).digest())

    def test_streamed_artifacts_can_start_a_fresh_run(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path

        for method in (NEC2(), Galerkin()):
            program = necneo.parse_program(SAVE)
            report = BytesIO()
            with TemporaryDirectory() as tmp:
                write_outputs(
                    program,
                    method.execute(program),
                    "nec2d",
                    output=None,
                    artifact_dir=Path(tmp),
                    stdout=report,
                    elapsed=0.0,
                )
                payload = (Path(tmp) / "NGF2D.NEC").read_bytes()
                saved = method.read_green(payload)
            self.assertIn(b"NUMERICAL GREEN", report.getvalue())
            _assert_same(
                method.simulate(READ, green=saved).results[0],
                method.simulate(DIPOLE + FEED + "EN\n").results[0],
            )
