"""FR field and trigger semantics on one synthetic seven-segment dipole."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import compare
from compatibility.contracts.probes import record
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.surface_reports import read_report
from necneo import DeckError, Unsupported, parse_program, simulate

GEOMETRY = "CE\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\n"
SOURCE = "EX 0 1 4 0 1\n"
PATTERN = "RP 0 2 1 1000 30 0 30 0\n"
GRID = "NE 0 1 1 1 .15 .05 .1\n"
LINEAR = "FR 0 3 0 0 220 10 360\n"
STEPS = (220, 230, 240)

# Observed frequencies under both native programs, in print order.
CASES = {
    "matched": (SOURCE + "FR 0 3 0 0 220 10 240\nXQ\n", STEPS),
    "conflicting": (SOURCE + LINEAR + "XQ\n", STEPS),
    "repeated": (SOURCE + "FR 0 3 0 0 220 0 360\nXQ\n", (220, 220, 220)),
    "ratio": ("FR 1 3 0 0 200 1.1 355\n" + SOURCE + PATTERN, (200, 220, 242)),
    "descending": (SOURCE + "FR 0 3 0 0 250 -15 220\nPT -1\nLD 4 1 4 4 10\nXQ\n", (250, 235, 220)),
    "reserved": (SOURCE + "FR 0 3 7 8 220 10 360 3 4 5\nXQ\n", STEPS),
    "zero_count": (SOURCE + "FR 0 0 0 0 200 17 360\n" + GRID, (200,)),
    "pending": (SOURCE + LINEAR + GRID + PATTERN, STEPS),
    "override": (SOURCE + LINEAR + "FR 0 2 0 0 250 5 255\nXQ\n", (250, 255)),
    "restart": (SOURCE + PATTERN + LINEAR + "XQ\n", (299.8, *STEPS)),
    "trailing": (SOURCE + PATTERN + LINEAR, (299.8,)),
    "trailing_empty": (SOURCE + "XQ\nFR\nPT -1\n", (299.8,)),
    "trailing_geom": (LINEAR, ()),
    "trailing_nx": (SOURCE + "XQ\n" + LINEAR + "NX\n" + GEOMETRY + SOURCE + "XQ\n", (299.8, 299.8)),
    "placeholder": (SOURCE + "FR\nPT 0 1 4 4\n" + LINEAR + "XQ\n", STEPS),
}
PINS = {
    "free": "9e7cef92a0e26ec2c3c59aa2b7462edd7ee7d333153483de348d393e492dee95",
    "fixed-bz": "017d26a2dbecc158c3dcfe3d4bb40569a16a4d26415705ec30eb163d228408cf",
}


def _deck(cards, fixed):
    lines = []
    for line in (GEOMETRY + cards + "EN\n").splitlines():
        row = record(line, fixed)
        if fixed and row.startswith("GW"):
            # The 1981 reconstruction uses I3 geometry tags.
            row = row[:2] + row[3:]
        lines.append(row)
    return ("\n".join(lines) + "\n").encode("ascii")


def _decks(dialect):
    decks = {name: _deck(cards, dialect == "fixed-bz") for name, (cards, _) in CASES.items()}
    key = sha(b"".join(name.encode() + b"\0" + data for name, data in decks.items()))
    if key != PINS[dialect]:
        raise driver.Guarded("review the FR control decks before native replay")
    return decks


class FrequencyCards(unittest.TestCase):
    def test_reported_frequencies_and_echoes(self):
        for dialect in PINS:
            for name, data in _decks(dialect).items():
                with self.subTest(dialect=dialect, name=name):
                    run = simulate(data, dialect=dialect)
                    report = read_report(run.listing)
                    samples = tuple(t.frequency_mhz for t in report.tables if t.kind == "frequency")
                    self.assertEqual(samples, CASES[name][1])
                    self.assertEqual(len(run.results), len(samples))
                    if name == "reserved":
                        (fr,) = [c for c in report.controls if c[2] == "FR"]
                        self.assertEqual(fr[3:], ((0, 3, 7, 8), (220, 10, 360, 3, 4, 5)))
                    if name == "pending":
                        fields = [t.kind for t in report.tables if t.kind in ("NE", "RP")]
                        self.assertEqual(fields, ["NE", "RP"] * 3)

    def test_invalid_consumed_frequencies_fail_before_any_matrix_work(self):
        for cards in ("FR\nXQ\n", "FR 0 3 0 0 220 -110 500\n" + PATTERN, "FR\nWG\n"):
            with self.subTest(cards=cards), patch("necneo.backend.prepare") as prepare:
                with self.assertRaisesRegex(DeckError, "invalid frequency") as caught:
                    simulate(GEOMETRY + SOURCE + "XQ\n" + cards + "EN\n")
                self.assertEqual((caught.exception.line, caught.exception.code), (6, "FR"))
                prepare.assert_not_called()

    def test_unused_fields_still_require_a_valid_card(self):
        with self.assertRaises(Unsupported):
            parse_program(GEOMETRY + "FR 2 3 0 0 220 10 240\nEN\n")
        for fields in ("0 -1 0 0 200 5", "0 3 0 0 200 5 bad", "0 3 0 0 200 5 1E500"):
            with self.subTest(fields=fields), self.assertRaises(DeckError):
                parse_program(GEOMETRY + "FR " + fields + "\nEN\n")

    @unittest.skipUnless(os.environ.get("NECNEO_NATIVE"), "needs both pinned Fortran builds")
    def test_native_frequency_cards(self):
        root = Path(os.environ["NECNEO_NATIVE"]).resolve()
        manifests = Path(driver.__file__).parents[1]
        for dialect, folder, program, manifest in (
            ("free", "reference", "nec2dx", "fortran"),
            ("fixed-bz", "printed", "nec", "printed"),
        ):
            exe = root / folder / program
            pin = json.loads((manifests / manifest / "build.json").read_text("ascii"))
            if digest(exe) != pin["executables"][program]["sha256"]:
                raise driver.Guarded(f"unexpected {program} executable")
            for name, data in _decks(dialect).items():
                with self.subTest(dialect=dialect, name=name), TemporaryDirectory() as folder:
                    work = Path(folder)
                    fixed = dialect == "fixed-bz"
                    if not fixed:
                        (work / "case.nec").write_bytes(data)
                    driver.invoke(exe, data if fixed else driver.INPUT, work, timeout=5)
                    self.assertEqual((work / f"{program}.stderr").read_bytes(), b"")
                    text = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
                    run = simulate(data, dialect=dialect)
                    score = compare(text, run.listing, deck=data)
                    self.assertTrue(score.passed, score.note)
