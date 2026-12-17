"""Full control sequence comparisons and separate candidate-only inventory checks."""

import os
from pathlib import Path
import unittest

import numpy as np

from compatibility.acceptance import compare
from compatibility.acceptance.inventory import PROFILES
from compatibility.fortran.pilot import listing_hash
from compatibility.sequences.reference import evidence
from necneo import Unsupported, simulate
from tests.test_card_scope import EVIDENCE, inventory_decks, read_rows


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
                score = compare(reference, simulate(probe.deck).listing)
                self.assertTrue(score.passed, score.note)
                passed += 1
        self.assertEqual((total, passed), (81, 81))


@unittest.skipUnless(os.environ.get("NECNEO_STUDY"), "expensive inventory replay")
class CandidateOnly(unittest.TestCase):
    def test_guarded_inputs(self):
        # Never launch Fortran for these inputs. No agreement vote is possible.
        decks = inventory_decks()
        for row in read_rows(EVIDENCE / "guarded.tsv"):
            with self.subTest(model=row["model"], profile=row["profile"]):
                data = decks[row["input_sha256"]]
                dialect, _ = PROFILES[row["profile"]]
                if row["wheel"] == "unsupported PL":
                    with self.assertRaises(Unsupported) as error:
                        simulate(data, dialect=dialect)
                    self.assertEqual((dialect, error.exception.code), ("fixed-bz", "PL"))
                    continue
                run = simulate(data, dialect=dialect)
                self.assertEqual(len(run.actions), int(row["actions"]))
                first = run.results[0]
                self.assertEqual(len(first.solution.currents), int(row["segments"]))
                z = complex(float(row["feed_R_ohm"]), float(row["feed_X_ohm"]))
                self.assertAlmostEqual(first.impedances[0], z, delta=1e-5)
                samples = 0
                for result in run.results:
                    self.assertTrue(np.isfinite(result.solution.currents).all())
                    self.assertTrue(np.isfinite(result.impedances).all())
                    for obs in result.observations:
                        samples += len(obs.points)
                        self.assertTrue(np.isfinite(obs.values).all())
                self.assertEqual(samples, int(row["samples"]))
                self.assertIn(" RUN TIME =", run.listing)
