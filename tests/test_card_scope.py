"""Every public mnemonic has one entry in the user's card guide."""

from pathlib import Path
import re
import unittest

from antsolve.cards import SUPPORTED


class CardScope(unittest.TestCase):
    def test_documented_cards_and_dialects(self):
        guide = Path(__file__).resolve().parents[1] / "docs/cards.md"
        rows = re.findall(
            r"^\| `([A-Z]{2})` \| (both|free only) \|",
            guide.read_text(encoding="utf-8"),
            re.MULTILINE,
        )
        self.assertCountEqual([code for code, _ in rows], SUPPORTED)
        self.assertEqual({code for code, dialect in rows if dialect == "free only"}, {"GH", "PL"})
