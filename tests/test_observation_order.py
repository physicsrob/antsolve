"""Historical observation order on a dipole, in both dialects."""

import unittest

from tests.reference.surfaces import read_report
from antsolve.compat import simulate

PROFILES = ("free", "fixed-bz")
MODEL = b"""CE Observation order probe
GW  1    9        0.        0.      -.25        0.        0.       .25      .001
GE
EX  0    1    5    0        1.
"""
CARDS = {
    "FR": b"FR  0    3    0    0      295.        2.",
    "FR1": b"FR  0    1    0    0      295.",
    "NE": b"NE  0    3    1    1       .25       .12        .2        .1        0.        0.",
    "NH": b"NH",
    "PT": b"PT -2",
    "RP": b"RP  0    3    2 1000       10.       20.       30.       20.",
    "RP2": b"RP  0    2    1    0       20.       40.       15.        0.",
    "XQ": b"XQ",
}


def deck(sequence):
    return MODEL + b"".join(CARDS[key] + b"\n" for key in sequence.split()) + b"EN\n"


def sweep(card, *observations):
    return tuple(
        (card, freq, kind, rows)
        for freq in (295, 297, 299)
        for kind, rows in (("feed", 1), *observations)
    )


# Ordered (trigger number, MHz, table, rows), replacement warnings.
E, H, RP = ("NE", 3), ("NH", 0), ("RP", 6)
REPLACED = ((1, 4, "NE"),)
IMMEDIATE = ((2, 299.8, "feed", 1), (2, 299.8, *H), (3, 299.8, *E), (4, 299.8, *RP))
CASES = {
    "FR NH NE RP": (sweep(5, E, RP), REPLACED),
    "NH NE RP FR": (IMMEDIATE, ()),
    "FR NE": ((), ()),
    "FR RP NE NH": (sweep(3, RP) + ((4, 299, *E), (5, 299, *H)), ()),
    "FR NH NE RP RP2": (sweep(5, E, RP) + ((6, 299, "RP", 2),), REPLACED),
    "FR1 NE": (((3, 295, "feed", 1), (3, 295, *E)), ()),
    "FR NH NE": ((), REPLACED),
    "FR NH RP": (sweep(4, H, RP), ()),
    "FR NH NE XQ": (sweep(5, E), REPLACED),
    "FR NH": ((), ()),
    "FR NH PT NE": ((), ((1, 5, "NE"),)),
    "FR NH FR NE": ((), ()),
}


class ObservationOrder(unittest.TestCase):
    def check_listing(self, sequence, dialect):
        data = deck(sequence)
        run = simulate(data, dialect=dialect)
        text = run.listing
        report = read_report(text)
        expected, warnings = CASES[sequence]
        actual = tuple(
            (t.card_number, t.frequency_mhz, t.kind, len(t.rows))
            for t in report.tables
            if t.kind in ("feed", "NE", "NH", "RP")
        )
        self.assertEqual(actual, expected)
        self.assertEqual(report.near_replacements, warnings)
        self.assertEqual(report.geometry_only_jobs, set() if expected else {1})
        self.assertEqual(dict(run.artifacts), {})
        if not expected:
            self.assertEqual(run.actions, ())

            self.assertEqual([t.kind for t in report.tables], ["segment"])

    def test_execution_order(self):
        for dialect in PROFILES:
            for sequence in CASES:
                with self.subTest(dialect=dialect, sequence=sequence):
                    self.check_listing(sequence, dialect)

    def test_only_deferred_requests_can_finish_without_a_solve(self):
        for sequence in ("NH", "FR1 NE", "FR FR1 NE", "FR NE RP", "FR NH XQ", "NH FR NE"):
            with self.subTest(sequence=sequence):
                data = deck(sequence)
                text = simulate(data).listing
                start = text.index("- - - - - - FREQUENCY - - - - - -")
                missing = text[:start] + "\n" + text[text.index(" ***** DATA CARD", start) :]
                with self.assertRaises(ValueError):
                    read_report(missing)

    def test_nx_resets_pending_sweep_and_requires_each_job(self):
        data = deck("FR NH")[:-3] + b"NX\n" + deck("NE")[:-3] + b"NX\n" + deck("FR NE")
        text = simulate(data).listing
        self.assertEqual(read_report(text).geometry_only_jobs, {1, 3})

        # The second job solved. Its feed cannot also satisfy a trigger in the third.
        invalid = "FR   0     1".join(text.rsplit("FR   0     3", 1))
        with self.assertRaises(ValueError):
            read_report(invalid)
