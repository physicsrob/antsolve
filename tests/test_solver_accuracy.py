"""Model-limit warnings are specific to modern calculations and stay out of reports."""

from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import warnings

import necneo
from compatibility import patch_join
from necneo.__main__ import main

WIRE = "GW 1 9 0 0 -.25 0 0 .25 .001\n"
CLOSE = "GW 2 9 0 .004 .25 0 .004 -.25 .001\n"


def deck(second=""):
    return "CE wire pair\n" + WIRE + second + "GE\nFR 0 1 0 0 300\nEX 0 1 5 0 1\nXQ\nEN\n"


class Accuracy(unittest.TestCase):
    def test_distinguish_ends_from_facing_runs(self):
        with self.assertWarnsRegex(necneo.AccuracyWarning, "spans 1 and 2"):
            necneo.simulate(deck(CLOSE))
        with warnings.catch_warnings():
            warnings.simplefilter("error", necneo.AccuracyWarning)
            for second in ("", CLOSE.replace(".004", ".05"), "GW 2 9 0 0 .25 0 0 .5 .001\n"):
                necneo.simulate(deck(second))
            necneo.compat.simulate(deck(CLOSE))
            with self.assertRaisesRegex(necneo.AccuracyWarning, "current crowding"):
                necneo.simulate(deck(CLOSE), subdivisions=2)

    def test_contact_warning(self):
        with self.assertWarnsRegex(necneo.AccuracyWarning, "Refine the surface"):
            necneo.simulate(patch_join.deck("up", True))

    def test_file_diagnostic_is_separate(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "case.nec"
            report = source.with_suffix(".out")
            source.write_text(deck(CLOSE), encoding="ascii")
            for extra in ([], ["--compat"]):
                with redirect_stderr(StringIO()) as out, warnings.catch_warnings():
                    warnings.simplefilter("always", necneo.AccuracyWarning)
                    self.assertEqual(main([*extra, str(source), "-o", str(report)]), 0)
                if extra:
                    self.assertEqual(out.getvalue(), "")
                else:
                    self.assertIn("nec-neo: accuracy warning: Parallel", out.getvalue())
                self.assertNotIn("current crowding", report.read_text())
                report.unlink()
