"""Active LD fields and cancellation on a seven-segment dipole."""

import unittest

from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate
from tests.fixtures.loads import BASE, CASES, FIXED, WIRE, _load_cards
from tests.reference.surfaces import read_report


class LoadFields(unittest.TestCase):
    def _check_pair(self, plain, padded):
        first, second = map(read_report, (plain, padded))
        self.assertNotEqual(first.controls, second.controls)
        self.assertEqual(first.tables, second.tables)
        for a, b in zip(first.layout, second.layout, strict=True):
            if a != b:
                for row in (a, b):
                    self.assertTrue(row.startswith(" ***** DATA CARD NO."))
                    self.assertIn("   LD ", row)

    def test_only_echo_changes(self):
        for dialect in ("free", "fixed-bz"):
            for name, (plain, padded) in CASES.items():
                with self.subTest(name=name, dialect=dialect):
                    run = simulate(padded, dialect=dialect)
                    self._check_pair(simulate(plain, dialect=dialect).listing, run.listing)
                    echoed = [c[3:] for c in read_report(run.listing).controls if c[2] == "LD"]
                    cards = [(c.ints, c.reals) for c in run.program.cards if c.code == "LD"]
                    self.assertEqual(echoed, cards)
                    if name == "wire":
                        label = "  WIRE  " if dialect == "free" else "  WIRE    "
                        row = "       1" + " " * 81 + "5.7471E+07   " + label
                        self.assertIn(row, run.listing.splitlines())
                    if name == "cancel":
                        self.assertEqual(run.results[1].execution.model.loads, ())
                        self.assertIn("THIS STRUCTURE IS NOT LOADED", run.listing)
                    if name == "replace":
                        (load,) = run.results[1].execution.model.loads
                        self.assertEqual(load[:5], (5, 1, 0, 0, 57471000))

    def test_invalid_cards_still_rejected(self):
        for cards in (("LD 5 1 0 0 0 1",), ("LD 6",), (FIXED, "LD -1")):
            with self.subTest(cards=cards), self.assertRaises(Unsupported):
                parse_program(_load_cards(*cards))
        for card in (WIRE + " bad", WIRE + " 1E500", "LD 4 1 8 8 50 10 2", "LD -1 0 0 0 bad"):
            with self.subTest(card=card), self.assertRaises(DeckError):
                parse_program(BASE + card + "\nXQ\nEN\n")
