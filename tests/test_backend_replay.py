"""Optional comparison of 81 control sequences against the complete NEC2DX listings."""

import os
from pathlib import Path
import unittest

from compatibility.acceptance import compare
from compatibility.fortran.pilot import listing_hash
from compatibility.sequences.reference import evidence
from necneo import Unsupported, simulate


@unittest.skipUnless(os.environ.get("NECNEO_STUDY"), "needs the native replay")
class NativeSequences(unittest.TestCase):
    def test_sequence_listings(self):
        root = Path(os.environ["NECNEO_STUDY"]) / "sequences"
        total = passed = 0
        for probe, expected in evidence():
            total += 1
            with self.subTest(name=probe.name):
                folder = root / probe.name
                self.assertEqual((folder / "case.nec").read_bytes(), probe.deck)
                self.assertEqual((folder / "nec2dx.status").read_text().strip(), "0")
                self.assertFalse((folder / "nec2dx.stderr").read_bytes())
                reference = (folder / "case.out").read_text("ascii")
                self.assertEqual(listing_hash(reference), expected["listing_sha256"])
                if probe.name in ("near_with_kernel", "near_over_ground"):
                    with self.assertRaises(Unsupported):
                        simulate(probe.deck)
                    continue
                score = compare(reference, simulate(probe.deck).listing)
                self.assertTrue(score.passed, score.note)
                passed += 1
        self.assertEqual((total, passed), (81, 79))
