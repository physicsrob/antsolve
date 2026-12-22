"""Control echoes on job boundaries and the RP XNDA switches in both profiles."""

import os
import unittest

from compatibility.acceptance import compare
from compatibility.contracts.probes import record
from compatibility.fortran import driver
from compatibility.fortran.build import sha
from compatibility.surface_reports import read_report
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate
from tests.native import readers
from tests.test_acceptance_coverage import drop_row

WIRE = (
    "CE",
    "GW  1    7        0.        0.      -.25        0.        0.       .25      .001",
    "GE",
    "EX 0 1 4 0 1",
)
FILL = " 0 4 4 4 0 0 0 1 1 1"


def _deck(*controls):
    return "".join(
        (c if c.startswith("GW") else record(c, True)) + "\n" for c in WIRE + controls
    ).encode("ascii")


def _rp(option, phis=2):
    return _deck("LD 4 1 4 4 25", f"RP 0 4 {phis} {option} 15 10 30 70", "EN")


CASES = {
    "finish": _deck("XQ", "EN"),
    "filled": _deck("XQ", "EN" + FILL),
    "discard": _deck("FR 0 3 0 0 290 5", "NE 0 1 1 1 1", "EN" + FILL),
    "restart": _deck("XQ", "NX" + FILL, *WIRE, "XQ", "EN" + FILL),
    "cut": _rp(1003, 1),
    **{str(i): _rp(i) for i in (1000, 1001, 1002, 1003, 1009, 2001, 1011, 1071, 1511, 9593)},
}


class ReportOptions(unittest.TestCase):
    def test_job_boundaries_only_consume_mnemonics(self):
        for dialect in ("free", "fixed-bz"):
            for name, jobs, solves in (("filled", 1, 1), ("discard", 1, 0), ("restart", 2, 2)):
                with self.subTest(name=name, dialect=dialect):
                    run = simulate(CASES[name], dialect=dialect)
                    self.assertEqual(len(run.program.structures), jobs)
                    self.assertEqual(len(run.results), solves)
                    report = read_report(run.listing)
                    echoes = [c[3:] for c in report.controls if c[2] in ("EN", "NX")]
                    self.assertEqual(
                        echoes, [((0, 4, 4, 4), (0.0, 0.0, 0.0, 1.0, 1.0, 1.0))] * jobs
                    )
            with self.assertRaises(DeckError):
                parse_program(CASES["filled"] + b"XQ\n", dialect=dialect)
            with self.assertRaises(DeckError):
                parse_program(_deck("XQ", "NX" + FILL), dialect=dialect)
        with self.assertRaises(DeckError):
            parse_program(_deck("EN")[:-1] + b" 1 bad\n")

    def test_switch_digits_and_samples(self):
        for dialect in ("free", "fixed-bz"):

            def tables(key):
                return read_report(simulate(CASES[key], dialect=dialect).listing).tables

            self.assertEqual(tables("filled"), tables("finish"))
            for key, canonical in (
                ("1003", "1001"),
                ("1009", "1001"),
                ("2001", "1001"),
                ("1071", "1011"),
                ("9593", "1511"),
            ):
                with self.subTest(dialect=dialect, key=key):
                    self.assertEqual(tables(key), tables(canonical))
            for key, average, rows in (
                ("1003", True, 8),
                ("1002", True, 0),
                ("1000", False, 8),
                ("cut", False, 4),
            ):
                report = tables(key)
                self.assertEqual(sum(t.kind == "average" for t in report), int(average))
                self.assertEqual(sum(len(t.rows) for t in report if t.kind == "RP"), rows)
        for option in (-1, 1600, 10000):
            with self.assertRaises(Unsupported):
                parse_program(_rp(option), dialect="fixed-bz")

    def test_wrong_identical_reports_are_still_rejected(self):
        for option in ("1003", "9593"):
            data = CASES[option]
            good = simulate(data).listing
            self.assertTrue(compare(good, good, deck=data).passed)
            (row,) = (line for line in good.splitlines() if "AVERAGE POWER GAIN=" in line)
            for bad in (
                good.replace(row, ""),
                drop_row(good, "RP"),
                good.replace("VERT.   HOR.", "MAJOR  MINOR"),
            ):
                self.assertNotEqual(good, bad)
                self.assertFalse(compare(bad, bad, deck=data).passed)

    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "needs both pinned Fortran builds")
    def test_native_controls(self):
        if (
            sha(b"".join(CASES.values()))
            != "a6967f418b50508f111a4b545aa3c2c9c331c2eec6054b50d06f957da71b91e6"
        ):
            raise driver.Guarded("review RP and terminator controls before native replay")
        for dialect, reference in readers():
            for name, data in CASES.items():
                with self.subTest(name=name, dialect=dialect):
                    text = reference(data)
                    score = compare(text, simulate(data, dialect=dialect).listing, deck=data)
                    self.assertTrue(score.passed, score.note)
