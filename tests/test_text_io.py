"""Verify the optional pinned text adapter in a process separate from Probe."""

import unittest

from experiments.reference.deck import fields
from experiments.reference.models import MODELS
from experiments.reference.text_io import TextIO, compare


class TextBridge(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.io = TextIO()

    def test_geometry_parser(self):
        for card in ["GW 0,7,0,0,-.25,0,0,.25,.001", "GE", "GE 1"]:
            self.assertEqual(self.io.card(card), fields(card, "free"))
        wire = (MODELS.parent / "fixed/fan_30.nec").read_text().splitlines()[4]
        self.assertEqual(wire[:2], "GW")
        self.assertIsNotNone(self.io.card(wire))
        self.assertNotEqual(self.io.card(wire), fields(wire, "fixed"))
        with self.assertRaises(ValueError):
            self.io.card("FR 0 1")

    def test_cpp_sections(self):
        for name in ["half", "crossed", "horizontal_g0", "grid"]:
            with self.subTest(name=name):
                result = compare(self.io, (MODELS / f"{name}.nec").read_text())
                self.assertEqual(result["ports"], result["inputs_equal"])
                self.assertEqual(result["segments"], result["current_numeric_equal"])
                self.assertEqual(result["sense_diff"], 0)
                self.assertEqual(result["gain_max_db"], 0)
                self.assertLess(result["printed_field_rel"], 1e-7)
