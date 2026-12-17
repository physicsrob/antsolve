"""Exercise end-to-end reports, independent challenges and the numerical boundary."""

import contextlib
import io
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import compatibility.backend as backend_module

from compatibility import audit
from compatibility.__main__ import main
from compatibility.backend import execute
from compatibility.cases import cases, ROOT
from compatibility.consumer import projection as plotting_projection
from compatibility.fortran.driver import DX, FREE, Guarded, prepare
from compatibility.lwa import projection as lwa_projection
from compatibility.program import Unsupported, parse_program
from compatibility.qualification import challenges, guide_values
from compatibility.reports import read_report, compare_reports
from compatibility.transport import abbreviate
from compatibility.writer import render


class CompatibilityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.decks = {d: {c.name: c.data for c in cases(d)} for d in ("free", "fixed", "fixed81")}
        cls.public = ROOT / "compatibility/models/free"

    def test_guide_replays_through_each_dialect_and_backend(self):
        for dialect in self.decks:
            for backend in ("torch", "numpy", "torch-op"):
                with self.subTest(dialect=dialect, backend=backend):
                    layout = "nec81" if dialect == "fixed81" else "nec2d"
                    data = self.decks[dialect]["example1"]
                    report = read_report(render(data, dialect, backend, layout))
                    values = guide_values(report)
                    self.assertEqual(len(values), 13)
                    self.assertEqual(values["XQ", "feed"], 82.7014 + 46.3198j)
                    self.assertEqual(values["NE", "feed"], 92.7014 + 41.9547j)
                    self.assertEqual(report.tables[-1].width, 122 if layout == "nec81" else 105)
                    self.assertLess(abs(abs(values["NE", "Ez_tip"]) - 380.32), 0.05)
                    self.assertLess(
                        abs(values["NE", "first_charge"] - (1.8292 + 3.1761j) * 1e-11), 1e-14
                    )

    def test_unchanged_solution_reused_and_reset(self):
        program = parse_program(self.decks["free"]["electric_magnetic"], "free")
        with patch("compatibility.backend._plan", wraps=backend_module._plan) as plan:
            a, b, c = list(execute(program, "numpy"))
            plan.assert_called_once()
        self.assertIs(a.solution, b.solution)
        self.assertIs(a.solution, c.solution)
        self.assertEqual([r.observations[0].grid.kind for r in (a, b, c)], ["NE", "NH", "RP"])
        self.assertEqual(b.observations[0].points.shape, (4, 3))
        new = parse_program(self.decks["free"]["next_job"], "free")
        one, two, three, four = execute(new, "numpy")
        self.assertIsNot(three.solution, four.solution)
        self.assertNotEqual(three.execution.job, four.execution.job)

    def test_signed_segment_topology_and_grounds(self):
        names = ("monopole", "folded", "fan_5", "grid")
        for name in names:
            with self.subTest(name=name):
                data = self.decks["free"][name]
                report = read_report(render(data, "free", "numpy"))
                table = report.tables[0]
                self.assertEqual(table.kind, "segment")
                self.assertEqual([r[0] for r in table.rows], list(range(1, len(table.rows) + 1)))
                if name == "monopole":
                    self.assertEqual(table.rows[0][8:11], (1, 1, 2))
                if name == "fan_5":
                    self.assertTrue(any(min(row[8:11]) < 0 for row in table.rows))

    def test_new_drive_reuses_one_matrix_and_matches_two_cold_solves(self):
        program = parse_program(self.decks["free"]["new_excitation"], "free")
        cls = backend_module.Plan
        for backend in ("numpy", "torch"):
            with self.subTest(backend=backend):
                with patch.object(cls, "assemble", autospec=True, side_effect=cls.assemble) as fill:
                    old, new, fields = list(execute(program, backend))
                fill.assert_called_once()
                self.assertIsNot(old.solution, new.solution)
                self.assertIs(new.solution, fields.solution)
                self.assertEqual(new.solution.fill_seconds, 0.0)
                self.assertNotEqual(old.execution.feeds, new.execution.feeds)
                for result in (old, new):
                    plan = backend_module._plan(result.execution, backend)
                    _, _, _, (a, _, c) = plan.solve(order="legacy", tile=64)
                    np.testing.assert_array_equal(
                        result.solution.currents, backend_module._host(a + c)
                    )
                changed = parse_program(self.decks["free"]["loads"], "free")
                with patch.object(cls, "assemble", autospec=True, side_effect=cls.assemble) as fill:
                    list(execute(changed, backend))
                self.assertEqual(fill.call_count, 4)

    def test_report_units_and_timing_changes_are_separate(self):
        text = render(self.decks["free"]["example1"], "free", "numpy")
        report = read_report(text)
        timer = next(line for line in text.splitlines() if "FILL=" in line)
        adjusted = text.replace(timer, timer[:29] + "  123.000" + timer[38:], 1)
        self.assertEqual(compare_reports(read_report(adjusted), report)["different_fields"], 0)
        for bad in (
            text.replace("SEC.", "MIN."),
            text.replace("SEC.", "MIN.", 1),
            text.replace("SERIES ", "SHUNT  "),
            text.replace("RUN TIME =", "RUN TIME -"),
            text.replace("IMPEDANCE (OHMS)", "IMPEDANCE (MHOS)"),
        ):
            self.assertNotEqual(text, bad)
            with self.assertRaises(ValueError):
                compare_reports(read_report(bad), report)

    def test_multiple_jobs_and_overwrites_in_listing(self):
        report = read_report(render(self.decks["free"]["next_job"], "free", "numpy"))
        self.assertEqual(
            [(t.job, t.frequency_mhz) for t in report.tables if t.kind == "feed"],
            [(1, 200), (1, 250), (1, 300), (2, 299.8)],
        )
        report = read_report(render(self.decks["free"]["fr_ne_nh_rp"], "free", "numpy"))
        self.assertEqual(report.near_replacements, ((1, 4, "NH"),))
        self.assertEqual(
            [t.kind for t in report.tables if t.kind in ("NE", "NH", "RP")], ["NH", "RP"] * 3
        )

    def test_finite_range_is_a_report_projection(self):
        data = (self.public / "funet-delta.nec").read_bytes()
        no_range = data.replace(b"10000. 0.", b"0. 0.")
        finite = read_report(render(data, "free", "numpy"))
        far = read_report(render(no_range, "free", "numpy"))
        a, b = [next(t for t in r.tables if t.kind == "RP") for r in (finite, far)]
        self.assertEqual([r[:8] for r in a.rows], [r[:8] for r in b.rows])
        self.assertEqual(a.rows[0][8] * 10000, b.rows[0][8])
        self.assertIn("VERT.", a.labels[1])
        self.assertEqual(len([t for t in finite.tables if t.kind == "range"]), 3)
        self.assertNotIn("average", {t.kind for t in finite.tables})

    def test_requested_angle_extent_survives_ground_clipping(self):
        data = (self.public / "funet-monopole.nec").read_bytes()
        report = read_report(render(data, "free", "numpy"))
        rp, avg = report.tables[-2:]
        self.assertEqual((rp.kind, avg.kind), ("RP", "average"))
        self.assertEqual(len(rp.rows), 182)
        self.assertEqual(avg.rows[0][1], 2.0)
        self.assertAlmostEqual(avg.rows[0][0], 0.9945, delta=0.001)

    def test_reader_projections_omit_information(self):
        data = self.decks["free"]["phased"]
        report = read_report(render(data, "free", "numpy"))
        (_, gains, _), lost, discarded = plotting_projection(report)
        self.assertEqual((lost, discarded), (1, 0))
        self.assertEqual(len(next(iter(gains.values()))), 3660)
        ports, gain, feeds, patterns = lwa_projection(report)
        self.assertEqual((len(ports), len(gain), feeds, len(patterns)), (1, 1860, 2, 1))
        data = self.decks["free"]["rp_xq_rp"]
        report = read_report(render(data, "free", "numpy"))
        self.assertEqual(plotting_projection(report)[2], 1)
        self.assertEqual(len(lwa_projection(report)[3]), 2)

    def test_detect_all_deliberate_mutations(self):
        for dialect in ("free", "fixed81"):
            with self.subTest(dialect=dialect):
                layout = "nec81" if dialect == "fixed81" else "nec2d"
                reports = {
                    name: render(self.decks[dialect][name], dialect, "numpy", layout)
                    for name in ("fr_rp", "phased", "example1", "fr_ne_nh_rp")
                }
                failures = list(challenges(reports.__getitem__))
                self.assertEqual(len({r["mutation"] for r in failures}), 27)
                for row in failures:
                    self.assertEqual(row["expected"], row["observed"], row)

    def test_unsupported_later_job_never_solves(self):
        data = self.decks["free"]["next_job"].replace(b"XQ\nEN", b"SP 0\nXQ\nEN")
        with patch("compatibility.backend._plan") as plan:
            with self.assertRaises(Unsupported):
                render(data, "free", "numpy")
            plan.assert_not_called()

    def test_scientific_and_format_errors_are_separate(self):
        data = self.decks["free"]["fr_rp"]
        text = render(data, "free", "numpy")
        expected = read_report(text)
        exact = compare_reports(expected, expected)
        self.assertEqual(exact["different_fields"], 0)
        changed = read_report(text.replace("WAVELENGTH= 1.4990E+00", "WAVELENGTH= 2.4990E+00", 1))
        result = compare_reports(changed, expected)
        self.assertEqual(result["different_fields"], 1)
        self.assertGreater(result["wavelength_rel"], 0.5)
        with self.assertRaisesRegex(ValueError, "frequency"):
            read_report(text.replace(" MHZ", " KHz"))

    def test_candidate_has_no_hidden_solver_fallback(self):
        for sample in ("guide01-04", "guide05", "udel-patch06", "funet-tonna"):
            raw = (self.public / f"{sample}.nec").read_bytes()
            with self.subTest(name=sample), self.assertRaises(Unsupported):
                render(raw, "free", "torch")
        with self.assertRaises(Unsupported):
            render(self.decks["free"]["horizontal_g2"], "free", "torch")

    def test_decimal_abbreviations_preserve_wire_bits(self):
        for name in ("loop_16", "sloped_45_g1", "split", "sloped_90_g1", "yagi_12"):
            before = self.decks["free"][name]
            after = abbreviate(before)
            self.assertEqual(
                parse_program(before, "free").executions, parse_program(after, "free").executions
            )
            with self.assertRaises(Guarded):
                prepare(before, FREE)
            if name == "sloped_90_g1":
                with self.assertRaises(Guarded):
                    prepare(after, DX)
            else:
                self.assertEqual(prepare(after, FREE)[0], after)
                self.assertEqual(abbreviate(after), after)

    def test_batch_rejects_partial_and_existing_outputs(self):
        with TemporaryDirectory() as root, contextlib.redirect_stderr(io.StringIO()):
            source = Path(root) / "job.nec"
            dest = Path(root) / "job.out"
            args = [str(source), "--dialect", "free", "--backend", "numpy", "-o", str(dest)]
            source.write_bytes(self.decks["free"]["next_job"] + b"\n")
            with self.assertRaises(SystemExit) as caught:
                main(args)
            self.assertEqual(caught.exception.code, 2)
            self.assertFalse(dest.exists())
            source.write_bytes(self.decks["free"]["fr_rp"])
            main(args)
            reference = dest.read_bytes()
            with self.assertRaises(SystemExit):
                main(args)
            self.assertEqual(dest.read_bytes(), reference)
            other = Path(root) / "other.out"
            with contextlib.redirect_stdout(io.StringIO()):
                audit.main([str(dest), str(dest)])
                for change, exitcode in (
                    (b"FREQUENCY= 1.0000E+02", 2),
                    (b"WAVELENGTH= 1.0000E+00", 1),
                ):
                    old = b"FREQUENCY= 2.0000E+02" if exitcode == 2 else b"WAVELENGTH= 1.4990E+00"
                    other.write_bytes(reference.replace(old, change, 1))
                    with self.assertRaises(SystemExit) as status:
                        audit.main([str(dest), str(other)])
                    self.assertEqual(status.exception.code, exitcode)


if __name__ == "__main__":
    unittest.main()
