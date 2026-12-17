"""Active LD fields and cancellation on a seven-segment dipole."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility.acceptance import compare
from compatibility.contracts.probes import record
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.surface_reports import read_report
from necneo import DeckError, Unsupported, parse_program, simulate

# Space-separated fixed-column records are accepted by both profiles.
BASE = (
    "CE\nGW  1    7        0.        0.      -.25        0.        0.       .25      .001\n"
    "GE\nEX  0    1    4    0        1.\n"
)
WIRE = "LD 5 1 0 0 57471000"
FIXED = "LD 4 1 4 0 50 -5"
CANCEL = "LD -1 1 4 4 10 20 30 40 50 60"


def _deck(*cards):
    controls = "".join(record(card, True) + "\n" for card in cards)
    return (BASE + controls + "XQ\nEN\n").encode("ascii")


# First the minimal form, then the same controls with unused fields filled in.
CASES = {
    "wire": (_deck(WIRE), _deck(WIRE + " 1")),
    "wire_all": (_deck("LD 5 0 0 0 1100000"), _deck("LD 5 0 0 0 1100000 1 2 3 4 5")),
    "fixed": (_deck(FIXED), _deck(FIXED + " 3 4 5 6")),
    "cancel": (_deck(FIXED, "XQ", "LD -1"), _deck(FIXED, "XQ", CANCEL)),
    "replace": (_deck(FIXED, "XQ", "LD -1", WIRE), _deck(FIXED, "XQ", CANCEL, WIRE + " 1")),
}
for kind in range(4):
    rlc = f"LD {kind} 1 4 4 10 1.E-8 1.E-9"
    CASES[f"rlc_{kind}"] = (_deck(rlc), _deck(rlc + " 4 5 6"))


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
                parse_program(_deck(*cards))
        for card in (WIRE + " bad", WIRE + " 1E500", "LD 4 1 8 8 50 10 2", "LD -1 0 0 0 bad"):
            with self.subTest(card=card), self.assertRaises(DeckError):
                parse_program(BASE + card + "\nXQ\nEN\n")

    @unittest.skipUnless(os.environ.get("NECNEO_NATIVE"), "needs both pinned Fortran builds")
    def test_native_listings(self):
        key = sha(b"".join(data for pair in CASES.values() for data in pair))
        if key != "542b9e2034d0d28d55ad94f245dba40d36fa6d7bf5e74b747001232c3ac1490f":
            raise driver.Guarded("review synthetic LD controls before native replay")
        root = Path(os.environ["NECNEO_NATIVE"]).resolve()
        for dialect, folder, solver, manifest in (
            ("free", "reference", "nec2dx", "fortran"),
            ("fixed-bz", "printed", "nec", "printed"),
        ):
            exe = root / folder / solver
            path = Path(driver.__file__).parents[1] / manifest / "build.json"
            pin = json.loads(path.read_text("ascii"))["executables"][solver]["sha256"]
            if digest(exe) != pin:
                raise driver.Guarded(f"unexpected {solver} executable")
            fixed = dialect == "fixed-bz"
            for name, pair in CASES.items():
                with self.subTest(name=name, dialect=dialect):
                    native = []
                    for data in pair:
                        with TemporaryDirectory() as directory:
                            work = Path(directory)
                            (work / "case.nec").write_bytes(data)
                            driver.invoke(exe, data if fixed else driver.INPUT, work, timeout=5)
                            self.assertEqual((work / f"{solver}.stderr").read_bytes(), b"")
                            output = work / ("nec.stdout" if fixed else "case.out")
                            native.append(output.read_text("ascii"))
                        listing = simulate(data, dialect=dialect).listing
                        score = compare(native[-1], listing, deck=data)
                        self.assertTrue(score.passed, score.note)
                    self._check_pair(*native)
