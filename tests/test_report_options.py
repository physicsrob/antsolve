"""Control echoes on job boundaries and the RP XNDA switches in both profiles."""

from functools import cache
import unittest

from tests.fixtures.cards import record
from tests.reference.surfaces import read_report
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate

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

            @cache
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
