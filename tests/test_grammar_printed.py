"""Keep the 1981 comment-card discrepancy visible without running native executables."""

from collections import Counter
import csv
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.grammar import printed, trials
from compatibility.grammar.replay import ARCHIVE
from compatibility.program import DeckError, parse_program

NONUPPER = {"first_CE", "second_CE", "lower_CE", "first_CM", "second_CM", "lower_CM"}


class HistoricalGrammar(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = dict(printed.decks())
        with printed.EVIDENCE.open(encoding="ascii", newline="") as stream:
            cls.rows = list(csv.DictReader(stream, delimiter="\t"))
        cls.observed = {(r["profile"], r["name"]): r for r in cls.rows}

    def test_exact_inputs_and_restored_results(self):
        self.assertEqual(len(self.cases), 36)
        self.assertEqual(len(self.rows), 72)
        self.assertEqual(set(self.observed), {(p, k) for p in printed.PROFILES for k in self.cases})
        for (profile, name), row in self.observed.items():
            self.assertEqual(row["input_sha256"], sha256(self.cases[name]).hexdigest())
            self.assertRegex(row["listing_sha256"], r"^[0-9a-f]{64}$")
            self.assertEqual(row["en"], row["trailer"])
        with ARCHIVE.open(encoding="ascii", newline="") as stream:
            earlier = {
                r["name"]: r
                for r in csv.DictReader(stream, delimiter="\t")
                if r["profile"] == "nec2dx-bz"
            }
        self.assertEqual(len(earlier), 30)
        self.assertEqual(set(earlier), {k for k, _ in trials("nec2dx-bz")})
        self.assertEqual(earlier, {k: self.observed["nec2dx-bz", k] for k in earlier})

    def test_only_comment_labels_change_interpretation(self):
        for name, deck in self.cases.items():
            with self.subTest(name=name):
                old = self.observed["nec", name]
                later = self.observed["nec2dx-bz", name]
                if name not in NONUPPER:
                    for key in old.keys() - {"profile", "listing_sha256"}:
                        self.assertEqual(old[key], later[key], key)
                    continue
                baseline = "upper_CM" if name.endswith("CM") else "point"
                self.assertNotEqual(deck, self.cases[baseline])
                self.assertEqual(deck[:2].upper() + deck[2:], self.cases[baseline])
                self.assertEqual((old["status"], old["en"], old["echo"]), ("0", "0", "-"))
                self.assertEqual((old["diagnostic"], old["channel"]), ("comment-label", "report"))
                self.assertEqual((old["tag"], old["v_real"], old["v_imag"]), ("-", "-", "-"))
                self.assertEqual(
                    (later["en"], later["v_real"], later["v_imag"]), ("1", "12.0", "0.0")
                )
                self.assertEqual(
                    later["listing_sha256"], self.observed["nec2dx-bz", baseline]["listing_sha256"]
                )
        complete = Counter(r["profile"] for r in self.rows if r["en"] == "1")
        self.assertEqual(complete, {"nec": 25, "nec2dx-bz": 31})

    def test_fixed_bz_parser_follows_restored_labels(self):
        missed_stops = set()
        for name, data in self.cases.items():
            with self.subTest(name=name):
                old = self.observed["nec", name]
                later = self.observed["nec2dx-bz", name]
                if later["en"] == "0":
                    with self.assertRaises(DeckError):
                        parse_program(data, "fixed-bz")
                    self.assertEqual(old["en"], "0")
                    continue
                program = parse_program(data, "fixed-bz")
                (event,) = program.executions
                self.assertEqual(program.cards[0].raw, data.decode("ascii").splitlines()[0])
                self.assertEqual(event.feeds, ((int(later["tag"]), 4),))
                self.assertEqual(
                    event.model.sources[0][-1],
                    complex(float(later["v_real"]), float(later["v_imag"])),
                )
                (ex,) = [c for c in program.cards if c.code == "EX"]
                self.assertEqual(ex.reals[:2], (float(later["f1"]), float(later["f2"])))
                if old["en"] == "0":
                    missed_stops.add(name)
        self.assertEqual(missed_stops, NONUPPER)

    def test_changed_deck_or_program_stops_before_execution(self):
        with patch.object(printed, "trials", return_value=[("point", b"CE\nEN\n")]):
            with self.assertRaisesRegex(ValueError, "changed fixed"):
                printed.decks()
        with TemporaryDirectory() as directory, patch.object(printed.driver, "invoke") as invoke:
            path = Path(directory)
            (path / "nec").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "unexpected executable"):
                printed.replay(path, path / "nec2dx-bz", path / "trial")
            invoke.assert_not_called()
            self.assertFalse((path / "trial").exists())
