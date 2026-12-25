"""Saved systems are program actions and may be reused by later jobs."""

import re
import unittest
from dataclasses import replace
from hashlib import sha256
from itertools import product
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DeckError, GreenResult, Unsupported, backend, parse_program
from antsolve.compat import execute, read_green, simulate
from antsolve.kernels import Plan, somnec
from tests.fixtures import FIXTURES, frozen, ngf, patch_join
from tests.fixtures.ngf import (
    CENTER,
    DIPOLE,
    DRIVE,
    FEED,
    FINITE,
    MONOPOLE,
    NEAR,
    PARASITIC,
    READ,
    RESTART,
    SAVE,
    SHORT_KH,
    STRAIGHT,
    splice,
)
from tests.fixtures.wires import GROUND_WIRE as SOIL
from tests.reference.surfaces import read_report


class Jobs(unittest.TestCase):
    def test_native_saved_dipole_and_complete_listing(self):
        source = (FIXTURES / "dipole.ngf").read_bytes()
        self.assertEqual(
            sha256(source).hexdigest(),
            "016f48ed128a2993089dba9b5fba20f7ba7591f65c0b4f1cfc9f41f922a17c0f",
        )
        run = simulate(
            b"CE Contract probe\nGF 1\nGE\nEX 0 1 4 0 1.\nRP 0 3 1 1000 0. 0. 45. 0.\nEN\n",
            green=read_green(source),
        )
        (result,) = run.results
        self.assertAlmostEqual(result.impedances[0], 82.6979 + 46.306j, delta=6e-5)
        # The NEC2DX reference in contracts/probes.tsv includes all columns.
        # Only elapsed time and the executable's own name vary.
        text = run.listing.replace(
            "NUMERICAL ELECTROMAGNETICS CODE (Antsolve)",
            "NUMERICAL ELECTROMAGNETICS CODE (NEC-2D)",
            1,
        )
        text = re.sub(
            r"(?m)^([ \t]*(?:FILL=|RUN TIME =).*)$",
            lambda m: re.sub(r"\d+\.\d+", "<time>", m[1]),
            text,
        )
        self.assertEqual(
            sha256(text.encode("ascii")).hexdigest(),
            "f05cc3beb0b1ac10c46ecfac5b08876eb8fd98490574b934f0563968e46b9d11",
        )

    def test_extended_kernel_mast_restart_matches_the_native_job(self):
        # Both historical executables give distinct EK answers after a branch
        # is attached to a saved mast. Ordinary-kernel jobs agree either way.
        mast = b"GW  1   10        0.        0.        0.        0.        0.       .25      .001\n"
        branches = (
            b"GW  2    7        0.        0.       .05        .2        0.       .03     .0008\n"
            b"GW  3    7        0.        0.       .05        0.        .2       .03     .0008\n"
            b"GW  4    7        0.        0.       .05       -.2        0.       .03     .0008\n"
            b"GW  5    7        0.        0.       .05        0.       -.2       .03     .0008\n"
        )
        header = b"CE Synthetic mast\n"
        ge = b"GE  1\n"
        for dialect, ek in product(("free", "fixed-bz"), (b"", b"EK\n")):
            with self.subTest(dialect=dialect, ek=bool(ek)):
                setup = ge + b"FR  0    1    0    0     299.8\n" + FINITE + ek
                writer = simulate(header + mast + setup + b"WG\nEN\n", dialect=dialect)
                saved = read_green(writer.saves[0].file.to_bytes(), dialect=dialect)
                via = simulate(
                    header + b"GF\n" + branches + ge + ek + DRIVE, dialect=dialect, green=saved
                )
                direct = simulate(header + mast + branches + setup + DRIVE, dialect=dialect)

                def feed(job):
                    tables = read_report(job.listing).tables
                    row = next(t for t in tables if t.kind == "feed").rows[0]
                    return complex(*row[6:8])

                ordinary = 12.0268 - 336.957j
                self.assertEqual(feed(via), 11.9338 - 333.675j if ek else ordinary)
                self.assertEqual(feed(direct), 11.9940 - 333.819j if ek else ordinary)

    def test_only_the_setup_with_a_late_save_retains_its_matrix(self):
        deck = DIPOLE + FEED + "LD 0 1 4 4 10\nXQ\nWG\nLD -1\nXQ\nEN\n"
        with patch.object(backend, "prepare", wraps=backend.prepare) as setups:
            run = simulate(deck)
        self.assertEqual([call.args[-1] for call in setups.call_args_list], [False, True, False])
        self.assertEqual(len(run.saves), 1)
        self.assertEqual(len(run.results), 3)

    def test_late_saves_share_the_file_only_within_one_preparation(self):
        deck = DIPOLE + FEED + "WG\nWG\nLD 0 1 4 4 10\nWG\nEN\n"
        run = simulate(deck)
        first, repeated, loaded = run.saves
        self.assertIs(first.file, repeated.file)
        self.assertIsNot(loaded.file, repeated.file)
        self.assertNotEqual(loaded.file.to_bytes(), first.file.to_bytes())
        self.assertIs(loaded.file.to_bytes(), run.artifacts["NGF2D.NEC"])

    def test_save_is_not_a_drive(self):
        run = simulate(SAVE)
        (save,) = run.actions
        self.assertIsInstance(save, GreenResult)
        self.assertEqual(run.results, ())
        self.assertEqual(run.saves, (save,))
        self.assertFalse(save.execution.new_solution)
        self.assertTrue(save.execution.matrix_setup)
        self.assertEqual(save.execution.model.sources, ())
        self.assertNotIn("POWER BUDGET", run.listing)
        self.assertNotIn("ANTENNA INPUT PARAMETERS", run.listing)
        self.assertEqual(dict(run.artifacts), {"NGF2D.NEC": save.file.to_bytes()})
        with self.assertRaises(TypeError):
            run.artifacts["test"] = b""
        self.assertEqual(save.file.comments, (" Fixed source-free system",))
        self.assertIs(run.listing, run.listing)
        self.assertIn("FUNCTION FILE ON TAPE", run.listing)
        with self.assertRaises(ValueError):
            read_report(run.listing.replace("FUNCTION FILE ON TAPE", "function file on tape"))

    def test_mismatched_file_frequency_rejected(self):
        run = simulate(SAVE)
        other = simulate(SAVE.replace("299.8", "255"))
        with self.assertRaisesRegex(ValueError, "mismatched saved file"):
            replace(run, actions=(replace(run.saves[0], file=other.saves[0].file),))

    def test_no_extension_does_not_refill(self):
        saved = simulate(SAVE)
        regular = simulate(DIPOLE + FEED + "EN\n")
        with patch.object(Plan, "assemble", side_effect=AssertionError):
            restart = simulate(READ, green=read_green(saved.artifacts["NGF2D.NEC"]))
            (actual,) = restart.results
            np.testing.assert_allclose(actual.impedances, regular.results[0].impedances)
            self.assertEqual(actual.added_unknowns, 0)
            self.assertEqual(dict(restart.artifacts), {})
            self.assertIn("NUMBER OF NEW UNKNOWNS IS   0", restart.listing)

    def test_continuation_reconnects_ground_and_preserves_native_timing_sections(self):
        # Both native hosts printed these impedances. GE acts on the
        # saved segments again, while the original operator stays frozen.
        cases = (
            (b"GN  1\n", b"", 41.949 + 24.455j, 75.5171 + 44.3274j),
            (b"GN  1\n", PARASITIC, 40.5243 + 22.5259j, 73.1034 + 41.2057j),
            (FINITE, b"", 33.6176 - 330.018j, 62.2863 - 598.102j),
            (FINITE, PARASITIC, 32.7399 - 331.035j, 60.7435 - 599.795j),
        )
        for dialect, (ground, extra, image, open_end) in product(("free", "fixed-bz"), cases):
            writer = MONOPOLE + ground + b"WG\nEN\n"
            saved = simulate(writer, dialect=dialect).saves[0].file
            for ge in (b"GE  1", b"GE", b"GE -1"):
                with self.subTest(dialect=dialect, ground=ground, extra=extra, ge=ge):
                    reader = RESTART + extra + ge + b"\n" + DRIVE
                    run = simulate(reader, green=saved, dialect=dialect)
                    (result,) = run.results
                    grounded = ge == b"GE  1"
                    z = image if grounded else open_end
                    self.assertAlmostEqual(result.impedances[0], z, delta=0.001)
                    self.assertEqual(result.added_unknowns, 7 if extra else 0)
                    report = read_report(run.listing)
                    rows = next(t.rows for t in report.tables if t.kind == "segment")
                    self.assertEqual(rows[0][8], int(grounded))
                    self.assertIn("ANTENNA ENVIRONMENT", run.listing)
                    self.assertEqual(
                        "MATRIX TIMING" in run.listing, dialect == "fixed-bz" or bool(extra)
                    )
                    inline = simulate(splice(writer, reader), dialect=dialect)
                    self.assertAlmostEqual(inline.results[0].impedances[0], z, delta=0.001)

    def test_unextended_gf_timer_follows_the_requested_layout(self):
        writer = MONOPOLE + FINITE + b"WG\nEN\n"
        reader = RESTART + b"GE  1\n" + DRIVE
        for dialect in ("free", "fixed-bz"):
            run = simulate(splice(writer, reader), dialect=dialect)
            self.assertEqual(run.render(layout="nec2d").count("MATRIX TIMING"), 1)
            self.assertEqual(run.render(layout="nec1981").count("MATRIX TIMING"), 2)

    def test_unextended_gf_can_render_with_a_smaller_storage_limit(self):
        # The 1981 layout allows 4,000 entries. Only the original layout
        # needs to store the factor. There are no new blocks to partition.
        for n in (63, 64, 65):
            with self.subTest(segments=n):
                run = simulate(
                    f"CE\nGW 1 {n} 0 0 -.24 0 0 .24 .001\nGE\nWG\nNX\n"
                    f"CE\nGF\nGE\nEX 0 1 {(n + 1) // 2} 0 1\nXQ\nEN\n"
                )
                saved = run.artifacts["NGF2D.NEC"]
                for layout in ("nec2d", "nec1981"):
                    report = run.render(layout=layout)
                    self.assertIn("NUMBER OF NEW UNKNOWNS IS   0", report)
                    self.assertNotIn("FILE STORAGE FOR NEW MATRIX SECTIONS", report)
                self.assertEqual(run.saves[0].file.to_bytes(), saved)

    def test_open_finite_ground_contact_requires_a_saved_grounded_end(self):
        writer = MONOPOLE + FINITE + b"WG\nEN\n"
        saved = simulate(writer).saves[0].file
        added = PARASITIC.replace(b".05", b" 0.")
        with self.assertRaisesRegex(Unsupported, "unverified ground contact"):
            parse_program(RESTART + added + b"GE\n" + DRIVE, green=saved)
        with self.assertRaisesRegex(Unsupported, "unverified ground contact"):
            parse_program(writer.replace(b"GE  1", b"GE"))

    def test_gf_near_e_uses_the_last_native_matrix_fill_in_this_program_only(self):
        writer = STRAIGHT + b"WG\nEN\n"
        # Printed |Ez| in V/m from an unextended NEC2DX continuation.
        prior = (
            (b"", 2.8855),
            (b"EK\n", 2.8820),
            (SHORT_KH, 2.8644),
        )
        for dialect in ("free", "fixed-bz"):
            saved = simulate(writer, dialect=dialect).saves[0].file
            reader = RESTART + b"GE\n" + NEAR
            for controls, dx in prior:
                first = STRAIGHT + controls + CENTER + b"XQ\nEN\n"
                for extra in (b"", PARASITIC):
                    with self.subTest(dialect=dialect, prior=controls, extra=extra):
                        deck = splice(first, RESTART + extra + b"GE\n" + NEAR)
                        run = simulate(deck, dialect=dialect, green=saved)
                        expected = dx if dialect == "free" else 2.8855
                        ez = run.results[-1].observations[0].values[0, 2]
                        self.assertAlmostEqual(
                            abs(ez), 2.8914 if extra else expected, delta=0.00005
                        )
            # The same file in a fresh call sees no previous matrix fill.
            run = simulate(reader, dialect=dialect, green=saved)
            ez = run.results[0].observations[0].values[0, 2]
            expected = 1232.2 if dialect == "free" else 2.8855
            self.assertAlmostEqual(abs(ez), expected, delta=expected * 5e-5)

    def test_discontinuity_after_gf_is_rejected_for_both_file_lifetimes(self):
        writer = STRAIGHT + b"WG\nEN\n"
        reader = RESTART + b"GE\nEX  5    1    5    0        1.\nXQ\nEN\n"
        for dialect in ("free", "fixed-bz"):
            saved = simulate(writer, dialect=dialect).saves[0].file
            for deck, green in ((reader, saved), (splice(writer, reader), None)):
                with self.subTest(dialect=dialect, imported=green is not None):
                    with self.assertRaisesRegex(Unsupported, "EX 5 after GF"):
                        parse_program(deck, green=green, dialect=dialect)

    def test_multiple_actions_cannot_reuse_earlier_file(self):
        before = ngf.write_deck("single")
        after = ngf.write_deck("mirror")
        first = ngf.deck("single_gr")
        second = ngf.deck("mirror_gr")
        self.assertEqual(first, second)
        program = splice(before, splice(first, splice(after, second)))
        for dialect, name in (("fixed-bz", "fort.20"), ("free", "NGF2D.NEC")):
            run = simulate(program, dialect=dialect)
            self.assertEqual([a.execution.job for a in run.actions], [1, 2, 3, 4])
            self.assertEqual([s.file.sections for s in run.saves], [1, 2])
            self.assertEqual([r.added_unknowns for r in run.results], [28, 28])
            self.assertEqual([r.solution.ports[0].segment for r in run.results], [32, 39])
            self.assertEqual(run.artifacts[name], run.saves[-1].file.to_bytes())
            self.assertNotEqual(run.artifacts[name], run.saves[0].file.to_bytes())
            self.assertAlmostEqual(run.results[-1].impedances[0], 44.4271 - 163.018j, delta=0.001)
            self.assertEqual(run.listing.count("GREEN'S FUNCTION FILE ON TAPE"), 2)

    def test_ordinary_factor_reused_by_writer_and_following_source(self):
        for controls, expected in (
            (FEED + "WG\n", [True, False]),
            ("WG\n" + FEED, [True, False]),
            ("WG\nWG\n" + FEED, [True, False, False]),
        ):
            with self.subTest(controls=controls):
                run = simulate(DIPOLE + controls + "EN\n")
                self.assertEqual([e.matrix_setup for e in run.program.executions], expected)
                self.assertEqual(len(run.results), 1)
                read_report(run.listing)
                saved = read_green(run.artifacts["NGF2D.NEC"])
                restart = simulate(READ, green=saved)
                np.testing.assert_allclose(restart.results[0].impedances, run.results[0].impedances)

    def test_contract_rejections_precede_matrix_assembly(self):
        saved = simulate(SAVE).saves[0].file
        with patch.object(Plan, "assemble", side_effect=AssertionError):
            with self.assertRaisesRegex(ValueError, "matching"):
                parse_program(READ, dialect="fixed-bz", green=saved)
            with self.assertRaisesRegex(DeckError, "supplied file"):
                simulate(READ)
            for x in ("FR 0 1 0 0 300", "GN 1", "WG", "LD 4 0 2 2 8", "LD 4 1 2 2 8"):
                with self.subTest(card=x), self.assertRaises(DeckError):
                    simulate(READ.replace("GE\n", "GE\n" + x + "\n"), green=saved)
            with self.assertRaisesRegex(DeckError, "first geometry"):
                simulate(READ.replace("GF", "GW 2 1 0 0 1 0 0 2 .01\nGF"), green=saved)
            with self.assertRaisesRegex(Unsupported, "one frequency"):
                simulate(SAVE.replace("FR 0 1 0 0 299.8", "FR 0 2 0 0 290 10"))

    def test_loaded_wires_and_bridging_ports(self):
        for name, (loaded, _, _) in frozen.CASES.items():
            if name == "global":
                continue
            with self.subTest(case=name):
                job = splice(frozen.writer(loaded), frozen.deck(name))
                run = simulate(job)
                control = simulate(frozen.deck(name, True))
                r, c = run.results[0], control.results[0]
                self.assertEqual(r.added_unknowns, 7)
                self.assertEqual(bool(run.saves[0].file.loading), loaded)
                np.testing.assert_allclose(r.impedances, c.impedances, atol=1e-9, rtol=1e-10)
                np.testing.assert_allclose(r.solution.currents, c.solution.currents, atol=1e-12)
                self.assertAlmostEqual(r.solution.loss, c.solution.loss, delta=1e-13)
                self.assertAlmostEqual(
                    r.solution.network_loss, c.solution.network_loss, delta=1e-13
                )

    def test_ground_and_saved_factors_ignore_the_callers_default_device(self):
        # Two cells exercise the symmetry transform and the embedded grid reader.
        deck = (
            "CE Mirrored wires\nGW 1 5 .1 0 .1 .1 0 .5 .001\nGX 1 100\nGE 1\n"
            "GN 2 0 0 0 13 .005\nFR 0 1 0 0 299.8\nWG\nNX\n"
            "CE Restart\nGF\nGE 1\nEX 0 1 3 0 1\nXQ\nEN\n"
        )
        expected = simulate(deck)
        before = torch.empty(0).device
        with torch.device("meta"):
            actions = execute(parse_program(deck))
            save = next(actions)
            self.assertEqual(torch.empty(0).device.type, "meta")
            restored = read_green(save.file.to_bytes())
            self.assertEqual(restored.ground_table.regions[0].device.type, "cpu")
            matrix = restored.matrix()
            result = next(actions)
            self.assertEqual(torch.empty(0).device.type, "meta")
            self.assertEqual(list(actions), [])
        self.assertEqual(torch.empty(0).device, before)
        self.assertEqual(save.file.to_bytes(), expected.artifacts["NGF2D.NEC"])
        torch.testing.assert_close(matrix, expected.saves[0].file.matrix())
        np.testing.assert_array_equal(
            result.solution.currents, expected.results[0].solution.currents
        )

    def test_ground_table_in_the_saved_file_overrides_unit_21(self):
        writer = SOIL.split("EX")[0] + "WG\nEN\n"
        gf = "CE Soil\nGF\nGE 1\nEX 0 1 6 0 1\nXQ\n"
        saved = simulate(writer).saves[0].file
        foreign = somnec.generate(2, 0.001, 10)
        with patch.object(somnec, "generate", side_effect=AssertionError):
            run = simulate(gf + "NX\n" + SOIL + "EN\n", green=saved, ground_table=foreign)
            a, b = run.results
            np.testing.assert_allclose(a.impedances, b.impedances)
            with self.assertRaisesRegex(Unsupported, "single matching"):
                simulate(gf + "NX\n" + SOIL.replace("13 .005", "10 .005") + "EN\n", green=saved)

    def test_added_wire_replaces_two_old_tests_and_appends_four_faces(self):
        for name in patch_join.CASES:
            with self.subTest(case=name):
                run = simulate(splice(patch_join.WRITER, patch_join.deck(name)))
                (result,) = run.results
                direct = simulate(patch_join.deck(name, direct=True)).results[0]
                np.testing.assert_allclose(result.impedances, direct.impedances, rtol=1e-9)
                m = result.execution.model
                if name == "gap":
                    self.assertEqual(m.suppressed_patches, ())
                    self.assertEqual(result.added_unknowns, 19)
                else:
                    self.assertEqual(m.suppressed_patches, (2,))
                    self.assertEqual(m.patches[1].center[2], 10000)
                    self.assertEqual(result.added_unknowns, 29 if name == "extra" else 17)
                    self.assertEqual(m.patch_connections[0][2], len(m.patches) - 3)
                    np.testing.assert_array_equal(
                        result.solution.patch_currents[1], [0.0, 0.0, 0.0]
                    )
                    self.assertIn("   0.00000**********", run.listing)
                    bad = run.listing.replace("   0.00000**********", "**********   0.00000", 1)
                    with self.assertRaises(ValueError):
                        read_report(bad)
                current = {p.center: v for p, v in zip(m.patches, result.solution.patch_currents)}
                for p, v in zip(direct.execution.model.patches, direct.solution.patch_currents):
                    np.testing.assert_allclose(current[p.center], v, atol=1e-12)
                read_report(run.listing)

    def test_geometric_symmetry_replicates_first_cell_loads(self):
        start = "CE Mirror\nGW 1 7 .125 0 -.25 .125 0 .25 .001\n"
        end = "EX 0 11 4 0 1\nRP 0 5 2 1000 10 20 20 60\nEN\n"
        for expand, first, image in [
            ("GX 10 100", 112.353 + 72.2091j, 92.3539 + 77.5289j),
            ("GW 11 7 -.125 0 -.25 -.125 0 .25 .001", 87.353 + 72.2091j, 117.354 + 77.5289j),
        ]:
            for tag, z in ((1, first), (11, image)):
                deck = start + expand + f"\nGE\nFR 0 1 0 0 299.8\nLD 4 {tag} 4 4 25\n" + end
                with self.subTest(expand=expand, tag=tag):
                    r = simulate(deck).results[0]
                    self.assertAlmostEqual(r.impedances[0], z, delta=0.001)
