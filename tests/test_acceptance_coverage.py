"""A matching pair of incomplete reports must never count as a success."""

import unittest

from compatibility.acceptance import compare
from compatibility.surface_reports import read_report
from necneo import simulate

WIRE = b"""CE Dipole
GW 1 11 0 0 .25 0 0 .75 .001
GE
EX 0 1 6 0 1
"""


def drop_row(text, kind, n=0):
    layout = read_report(text).layout
    lines = text.splitlines(keepends=True)
    del lines[
        [i for i, entry in enumerate(layout) if isinstance(entry, tuple) and entry[0] == kind][n]
    ]
    return "".join(lines)


class Completeness(unittest.TestCase):
    def listing(self, controls):
        deck = WIRE + controls + b"EN\n"
        text = simulate(deck).listing
        result = compare(text, text, deck=deck)
        self.assertTrue(result.passed, result.note)
        return text, deck

    def incomplete(self, text, deck):
        result = compare(text, text, deck=deck)
        self.assertFalse(result.passed)
        self.assertIsNone(result.numerical)
        self.assertIn("reference completeness", result.note)

    def test_whole_grid_and_echo_checked_even_if_both_sides_omit_them(self):
        text, deck = self.listing(b"RP 0 8 2 1000 10 20 10 50\n")
        self.incomplete(drop_row(text, "RP"), deck)
        start = text.index("- - - RADIATION PATTERNS - - -")
        end = text.index(" ***** DATA CARD", start)
        self.incomplete(text[:start] + "\n" + text[end:], deck)
        another, _ = self.listing(b"XQ\n")
        self.incomplete(another, deck)

    def test_last_near_card_in_sweep_and_horizon_clipping(self):
        controls = b"GN 1\nFR 0 2 0 0 290 10\nNE 0 2 1 1 1 2 3 4\nNH 0 1 3 1 1 2 3 0 1\nRP 0 6 2 0 15 10 30 30\n"
        text, deck = self.listing(controls)
        self.assertEqual([len(t.rows) for t in read_report(text).tables if t.kind == "RP"], [6, 6])
        for kind in ("NH", "RP", "current"):
            with self.subTest(kind=kind):
                self.incomplete(drop_row(text, kind, -1), deck)
        f = text.rindex("- - - - - - FREQUENCY - - - - - -")
        self.incomplete(text[:f] + "\n" + text[text.index(" ***** DATA CARD", f) :], deck)

    def test_xq_and_charge_selection(self):
        text, deck = self.listing(b"PT -1\nPQ 0 1 2 4\nXQ 3\n")
        for kind in ("charge", "RP"):
            self.incomplete(drop_row(text, kind), deck)
        self.listing(
            b"FR 0 2 0 0 230 20\nNE 0 1 1 1 2 3 4\nEX 0 1 2 0 .5\nXQ\nRP 0 3 2 0 30 15 45 60\nXQ\n"
        )

    def test_order_with_equal_row_count(self):
        text, deck = self.listing(b"RP 0 9 2 0 -20 15 5.123456 30\n")
        lines = text.splitlines(keepends=True)
        start = read_report(text).layout.index(("RP", 120))
        lines[start], lines[start + 1] = lines[start + 1], lines[start]
        self.incomplete("".join(lines), deck)

    def test_missing_second_feed_or_restarted_solution(self):
        text, deck = self.listing(b"EX 0 1 3 0 .1\nXQ\n")
        self.incomplete(drop_row(text, "feed", -1), deck)
        for change in (b"FR 0 1 0 0 305", b"EX 0 1 3 0 .1", b"LD 4 1 5 5 30"):
            with self.subTest(change=change):
                text, deck = self.listing(b"XQ\n" + change + b"\nXQ\n")
                start = text.index("\n", text.rindex("   XQ ")) + 1
                self.incomplete(text[:start] + text[text.index(" ***** DATA CARD", start) :], deck)
