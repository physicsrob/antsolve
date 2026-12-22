"""Trailing EX fields on ordinary and charge-discontinuity dipole feeds."""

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

WIRE = "CE Dipole\nGW  2   11        0.        0.      -.25        0.        0.       .25      .001\nGE\n"
SWEEP = "FR 0 2 0 0 250 50"
NT = "NT 2 2 2 5 .012 .006 -.01 -.005 .016 .003"
GRID = "RP 0 3 1 1000 15 0 30"


def _deck(kind, drive, *before, trigger="XQ"):
    cards = (*before, f"EX {kind} 2 6 {drive}", trigger, "EN")
    return (WIRE + "".join(record(v, True) + "\n" for v in cards)).encode("ascii")


def pairs():
    """A compact card followed by an equivalent one with trailing values."""
    cases = {}
    for k in (0, 5):
        cases[k, "trailing"] = (
            _deck(k, "0 1", trigger=GRID),
            _deck(k, "0 1 0 0 0 0 .0002", trigger=GRID),
        )
        cases[k, "complex"] = (
            _deck(k, "0 .75 -.25", SWEEP),
            _deck(k, "0 .75 -.25 75 4 5 6", SWEEP),
        )
        cases[k, "peak"] = _deck(k, "1 1", SWEEP), _deck(k, "1 1 0 -75 4 5 6", SWEEP)
        cases[k, "scale"] = _deck(k, "1 1 0 75", SWEEP), _deck(k, "1 1 0 75 4 5 6", SWEEP)
    cases[0, "diagnostic"] = _deck(0, "10 1", NT), _deck(0, "10 1 0 75 4 5 6", NT)
    cases[0, "single"] = _deck(0, "1 1 0 75"), _deck(0, "1 1 0 75 4 5 6")
    return cases


class ExcitationFields(unittest.TestCase):
    def test_voltage_echo_and_normalization(self):
        for dialect in ("free", "fixed-bz"):
            for (kind, name), (plain, padded) in pairs().items():
                with self.subTest(dialect=dialect, kind=kind, name=name):
                    run = simulate(padded, dialect=dialect)
                    report = read_report(run.listing)
                    control = read_report(simulate(plain, dialect=dialect).listing)
                    self.assertEqual(report.tables, control.tables)
                    self.assertNotEqual(report.controls, control.controls)
                    (card,) = [c for c in run.program.cards if c.code == "EX"]
                    (echo,) = [c for c in report.controls if c[2] == "EX"]
                    self.assertEqual(echo[3:], (card.ints, card.reals))
                    if name == "trailing":
                        self.assertEqual(card.reals, (1, 0, 0, 0, 0, 0.0002))
                    result = run.results[-1]
                    voltage = 0.75 - 0.25j if name == "complex" else 1 + 0j
                    self.assertEqual(result.solution.ports[0].voltage, voltage)
                    self.assertEqual(result.solution.asymmetry is not None, name == "diagnostic")
                    summary = result.impedance_sweep
                    if name in ("peak", "scale"):
                        peak = max(abs(r.impedances[0]) for r in run.results)
                        self.assertEqual(summary.reference_ohm, peak if name == "peak" else 75)
                    else:
                        self.assertIsNone(summary)

    def test_invalid_fields_and_unsupported_requests(self):
        for kind, option in ((4, 0), (0, 11), (0, 2), (5, 10)):
            with self.subTest(kind=kind, option=option), self.assertRaises(Unsupported):
                parse_program(_deck(kind, f"{option} 1 0 75 4 5 6"))
        with self.assertRaisesRegex(Unsupported, "EX 5 requires"):
            parse_program(_deck(5, "0 1 0 0 0 0 .0002", "EK"))
        for value in ("bad", "1E500"):
            with self.subTest(value=value), self.assertRaises(DeckError):
                parse_program(WIRE + f"EX 0 2 6 0 1 0 0 0 0 {value}\nXQ\nEN\n")

    @unittest.skipUnless(os.environ.get("ANTSOLVE_NATIVE"), "needs both pinned Fortran builds")
    def test_pinned_voltage_cards(self):
        inputs = pairs()
        key = sha(b"".join(data for pair in inputs.values() for data in pair))
        if key != "13ec7b1a2e6861c52538be29203b60caa8449e9e0e23bd8b915dff7c5168c3ef":
            raise driver.Guarded("review EX controls before replay")
        for dialect, reference in readers():
            for name, pair in inputs.items():
                with self.subTest(dialect=dialect, name=name):
                    tables = []
                    for data in pair:
                        ref = reference(data)
                        tables.append(read_report(ref).tables)
                        run = simulate(data, dialect=dialect)
                        score = compare(ref, run.listing, deck=data)
                        self.assertTrue(score.passed, score.note)
                    self.assertEqual(*tables)
