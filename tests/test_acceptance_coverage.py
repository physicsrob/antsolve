"""A matching pair of incomplete reports must never count as a success."""

import os
from pathlib import Path
import unittest

from compatibility.acceptance import compare
from compatibility.acceptance.inventory import fixtures
from compatibility.surface_reports import read_report
from antsolve.compat import simulate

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


def repeat_first_visit(text):
    """Replace the entire middle frequency visit, preserving all row counts."""
    lines = text.splitlines(keepends=True)
    first, second, third = [
        i for i, item in enumerate(read_report(text).layout) if item == ("frequency",)
    ]
    lines[second:third] = lines[first:second]
    return "".join(lines)


def repeat_near_point(text, kind):
    lines = text.splitlines(keepends=True)
    first = next(
        i
        for i, item in enumerate(read_report(text).layout)
        if isinstance(item, tuple) and item[0] == kind
    )
    lines[first + 1] = lines[first]
    return "".join(lines)


def drop_section(text, first, following):
    lines = text.splitlines(keepends=True)
    start = next(i for i, line in enumerate(lines) if line.strip() == first)
    end = next(i for i, line in enumerate(lines) if i > start and line.strip() == following)
    del lines[start:end]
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

    def test_frequency_visits_follow_the_echoed_sweep(self):
        for fr in (b"0 3 0 0 18.068 .05", b"0 3 0 0 250 -15", b"1 3 0 0 200 1.1"):
            with self.subTest(fr=fr):
                text, deck = self.listing(b"FR " + fr + b"\nRP 0 2 1 0 30 5 10\n")
                self.incomplete(repeat_first_visit(text), deck)
        # A repeated frequency is legal if requested. FR can replace an
        # unconsumed sweep, and an unused trailing FR has no printed visits.
        self.listing(b"FR 1 2 0 0 220 1.1\nFR 0 3 0 0 250 0\nXQ\nFR 0 2 0 0 100 20\n")
        # The multiplier echoes as 1.00002. Its rounding can account for the
        # third visit printing 100.01 MHz, but cannot account for 100.02 MHz.
        text, deck = self.listing(b"FR 1 3 0 0 100.0001 1.00002499\nXQ\n")
        expected = "FREQUENCY= 1.0001E+02"
        self.assertIn(expected, text)
        self.incomplete(text.replace(expected, "FREQUENCY= 1.0002E+02"), deck)

    def test_saved_system_consumes_the_frequency_header_before_a_drive(self):
        deck = WIRE.replace(b"EX ", b"FR 0 1 0 0 299.8\nWG\nEX ") + b"XQ\nEN\n"
        run = simulate(deck)
        result = compare(
            run.listing,
            run.listing,
            deck=deck,
            reference_files=run.artifacts,
            candidate_files=run.artifacts,
        )
        self.assertTrue(result.passed, result.note)

    def test_near_coordinates_and_order_even_when_counts_agree(self):
        for code, grid in (
            (b"NE", b"0 2 2 2 1 2 3 -.1 .2 .3"),
            (b"NH", b"1 2 2 2 1 30 60 .2 45 -15"),
        ):
            with self.subTest(code=code):
                text, deck = self.listing(b"FR 0 2 0 0 290 10\n" + code + b" " + grid + b"\nXQ\n")
                self.incomplete(repeat_near_point(text, code.decode("ascii")), deck)
        # The control echo rounds 123.45649 to 123.456, whereas the first
        # printed observation is 123.4565. The two listings must still agree.
        text, deck = self.listing(b"NE 0 2 1 1 123.45649 2 3 .01\n")
        self.assertIn("123.4565", text)
        altered = text.replace("123.4565", "123.4564", 1)
        self.assertFalse(compare(text, altered, deck=deck).behavior)

    def test_segment_total_survives_matching_current_omission(self):
        text, deck = self.listing(b"XQ\n")
        self.incomplete(drop_row(drop_row(text, "segment", -1), "current", -1), deck)

    def test_network_declarations_and_terminals_required_until_cancelled(self):
        text, deck = self.listing(b"TL 1 2 1 10 300 .25\nXQ\nNT 0 -1\nXQ\n")
        start = "- - - NETWORK DATA - - -"
        terminal = "- - - STRUCTURE EXCITATION DATA AT NETWORK CONNECTION POINTS - - -"
        end = "- - - ANTENNA INPUT PARAMETERS - - -"
        for a, b in ((start, terminal), (terminal, end), (start, end)):
            self.incomplete(drop_section(text, a, b), deck)

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs archived public reports")
    def test_public_reports_reject_matching_corruption(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        changes = {
            "funet-delta": repeat_first_visit,
            "funet-lpda": lambda t: drop_section(
                t, "- - - NETWORK DATA - - -", "- - - ANTENNA INPUT PARAMETERS - - -"
            ),
            "guide01-04": lambda t: repeat_near_point(t, "NE"),
            "udel-wire01": lambda t: drop_row(drop_row(t, "segment", -1), "current", -1),
        }
        for case in fixtures("public", names=tuple(changes)):
            with self.subTest(model=case.model, profile=case.profile):
                deck, text = case.load(root)
                baseline = compare(text, text, deck=deck)
                self.assertTrue(baseline.passed, baseline.note)
                self.incomplete(changes[case.model.split("/")[1]](text), deck)
