"""Cross-check the published card index against shipped decks and native controls."""

from collections import Counter
import csv
from pathlib import Path
import re
import unittest

from compatibility import cases
from compatibility.contracts.audit import BASE
from compatibility.models import corpus
from compatibility.printed_candidate import trials
from antsolve.cards import SUPPORTED
from tests import test_wire_geometry_reference as geometry
from tests import test_wire_shapes_reference as shapes

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "compatibility/acceptance/evidence/phase3"


def read_rows(path):
    with path.open(encoding="utf8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def labels(data):
    return {line[:2].decode("ascii").upper() for line in data.splitlines()}


def inventory_decks():
    decks = [t.case.data for t in trials()]
    decks.extend(case.data for case in cases.cases("free"))
    decks.extend(p.read_bytes() for p in (corpus.HERE / "free").glob("*.nec"))
    return {corpus.sha(data): data for data in decks}


class CardScope(unittest.TestCase):
    def test_documented_occurrences_and_complementary_controls(self):
        by_hash = {key: labels(data) for key, data in inventory_decks().items()}
        scores = read_rows(EVIDENCE / "inventory/scorecard.tsv")
        counts = {"fixed": Counter(), "free": Counter()}
        self.assertEqual(len(scores), 300)
        for row in scores:
            if row["status"] == "pass":
                counts[row["profile"]].update(by_hash[row["input_sha256"]])

        page = (ROOT / "docs/cards.md").read_text(encoding="utf8")
        entries = re.findall(r"^\| `([A-Z]{2})` \| (\d+|—) \| (\d+) \|", page, re.M)
        self.assertEqual(len(entries), len(SUPPORTED))
        self.assertEqual({code for code, *_ in entries}, SUPPORTED)
        self.assertEqual(SUPPORTED, BASE | {"GH", "PL"})
        for code, fixed, free in entries:
            with self.subTest(card=code):
                self.assertEqual(fixed, str(counts["fixed"][code]) if code in BASE else "—")
                self.assertEqual(free, str(counts["free"][code]))

        native = EVIDENCE / "native"
        extra = Counter(code for data in geometry.preflight().values() for code in labels(data))
        controls = (native / "wire-controls.txt").read_text(encoding="ascii")
        shape_decks = {corpus.sha(data): labels(data) for data in shapes.checked_inputs().values()}
        for solver, profile, expected in (("nec", "fixed", BASE), ("nec2dx", "free", SUPPORTED)):
            self.assertIn(f"{solver} 51 native controls verified", controls)
            present = extra.copy()
            for row in read_rows(native / "wire-shapes.tsv"):
                if row["solver"] == solver:
                    self.assertEqual(row["pass"], "1")
                    present.update(shape_decks[row["input_sha256"]])
            self.assertEqual(set(counts[profile]) | set(present), expected)
            self.assertEqual((present["GA"], present["GC"], present["GD"]), (11, 8, 11))
            self.assertEqual(present["GH"], 9 if profile == "free" else 0)

    def test_candidate_only_measurements_retain_every_reference_guard(self):
        guarded = read_rows(EVIDENCE / "guarded.tsv")
        self.assertEqual(len(guarded), 12)
        self.assertEqual(
            Counter(r["wheel"] for r in guarded), {"completed": 8, "unsupported PL": 4}
        )
        manifest = read_rows(EVIDENCE / "inventory/scorecard.tsv")
        keys = ("model", "profile", "input_sha256")
        self.assertCountEqual(
            [
                tuple(row[k] for k in keys) + (row["note"],)
                for row in manifest
                if row["status"] == "guarded"
            ],
            [tuple(row[k] for k in keys) + (row["native_guard"],) for row in guarded],
        )
