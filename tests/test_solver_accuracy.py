"""Model-limit warnings are specific to default calculations and stay out of reports."""

from contextlib import redirect_stderr
from dataclasses import replace
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import warnings

import antsolve
from compatibility import patch_join
from antsolve.__main__ import main
from antsolve.design import PerfectGround
from antsolve.solvers.accuracy import _closed_surface

WIRE = "GW 1 9 0 0 -.25 0 0 .25 .001\n"
CLOSE = "GW 2 9 0 .004 .25 0 .004 -.25 .001\n"


def deck(second=""):
    return "CE wire pair\n" + WIRE + second + "GE\nFR 0 1 0 0 300\nEX 0 1 5 0 1\nXQ\nEN\n"


class Accuracy(unittest.TestCase):
    def test_distinguish_ends_from_facing_runs(self):
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "spans 1 and 2"):
            antsolve.simulate(deck(CLOSE))
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            for second in ("", CLOSE.replace(".004", ".05"), "GW 2 9 0 0 .25 0 0 .5 .001\n"):
                antsolve.simulate(deck(second))
            antsolve.compat.simulate(deck(CLOSE))
            with self.assertRaisesRegex(antsolve.AccuracyWarning, "current crowding"):
                antsolve.simulate(deck(CLOSE), subdivisions=2)

    def test_coincident_spans_report_both_ids_and_endpoints(self):
        for a, b in ((-0.25, 0.25), (0.25, -0.25)):
            text = (
                deck(f"GW 2 1 0 0 {a} 0 0 {b} .001\n")
                .replace("GW 1 9", "GW 1 1")
                .replace("1 5 0 1", "1 1 0 1")
            )
            with (
                self.assertWarns(antsolve.AccuracyWarning),
                self.assertRaisesRegex(antsolve.Unsupported, r"spans 1 and 2 duplicate .*0.25\) m"),
            ):
                antsolve.simulate(text)

    def test_trailing_frequency_is_detected_per_job(self):
        base = deck()
        misplaced = base.replace("FR 0 1 0 0 300\n", "").replace(
            "EN\n", "FR 0 21 0 0 .98 .002\nEN\n"
        )
        text = misplaced.replace("EN\n", "NX\n") + base
        with self.assertWarnsRegex(
            antsolve.AccuracyWarning, r"Unused FR on line 6.*job 1 used 299.8 MHz"
        ):
            first, second = antsolve.simulate(text).results
        self.assertEqual((first.frequency_mhz, second.frequency_mhz), (299.8, 300.0))
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            self.assertEqual(len(antsolve.compat.simulate(text).results), 2)
            self.assertEqual(
                len(antsolve.simulate(base.replace("EN\n", "FR 0 1 0 0 302\nXQ\nEN\n")).results), 2
            )

    def test_contact_warning(self):
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "Refine the surface"):
            antsolve.simulate(patch_join.deck("up", True))

    def test_area_and_first_moments(self):
        from experiments.solvers.validation import cube

        text = cube.deck("corner", 300, 11, 8)
        patches = antsolve.parse_program(text).executions[0].model.patches
        self.assertTrue(_closed_surface(patches, PerfectGround()))
        self.assertFalse(_closed_surface(patches, None))
        self.assertFalse(_closed_surface(patches[1:], PerfectGround()))
        # Two opposed sheets cancel the area vector but miss the sides.
        front = antsolve.Patch((0.0, 0.0, 0.1), (1, 0, 0), (0, 1, 0), 1.0)
        back = replace(front, center=(0.0, 0.0, -0.1), sign=-1.0)
        self.assertFalse(_closed_surface((front, back), None))
        self.assertFalse(_closed_surface((front, replace(front, sign=-1.0)), None))

    def test_thin_reflector(self):
        sheet = "SM 2 2 -.3 .2 -.3 -.3 .2 .3\nSC 0 0 .3 .2 .3\n"
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "closed body"):
            antsolve.simulate(deck(sheet))
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            antsolve.compat.simulate(deck(sheet))

    def test_file_diagnostic_is_separate(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "case.nec"
            report = source.with_suffix(".out")
            source.write_text(deck(CLOSE), encoding="ascii")
            for extra in ([], ["--compat"]):
                with redirect_stderr(StringIO()) as out, warnings.catch_warnings():
                    warnings.simplefilter("always", antsolve.AccuracyWarning)
                    self.assertEqual(main([*extra, str(source), "-o", str(report)]), 0)
                if extra:
                    self.assertEqual(out.getvalue(), "")
                else:
                    self.assertIn("antsolve: accuracy warning: Parallel", out.getvalue())
                self.assertNotIn("current crowding", report.read_text())
                report.unlink()
