"""Historical observation order on a dipole, with an optional paired native replay."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility.acceptance import compare
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.surface_reports import read_report
from necneo import simulate


NATIVE = os.environ.get("NECNEO_NATIVE")
PROFILES = {"free": ("reference/nec2dx", "fortran"), "fixed-bz": ("printed/nec", "printed")}
MODEL = b"""CE Observation order probe
GW  1    9        0.        0.      -.25        0.        0.       .25      .001
GE
EX  0    1    5    0        1.
"""
CARDS = {
    "FR": b"FR  0    3    0    0      295.        2.",
    "FR1": b"FR  0    1    0    0      295.",
    "NE": b"NE  0    3    1    1       .25       .12        .2        .1        0.        0.",
    "NH": b"NH",
    "PT": b"PT -2",
    "RP": b"RP  0    3    2 1000       10.       20.       30.       20.",
    "RP2": b"RP  0    2    1    0       20.       40.       15.        0.",
    "XQ": b"XQ",
}


def deck(sequence):
    return MODEL + b"".join(CARDS[key] + b"\n" for key in sequence.split()) + b"EN\n"


def sweep(card, *observations):
    return tuple(
        (card, freq, kind, rows)
        for freq in (295, 297, 299)
        for kind, rows in (("feed", 1), *observations)
    )


# Ordered (trigger number, MHz, table, rows), replacement warnings, printed fields.
E, H, RP = ("NE", 3), ("NH", 0), ("RP", 6)
REPLACED = ((1, 4, "NE"),)
IMMEDIATE = ((2, 299.8, "feed", 1), (2, 299.8, *H), (3, 299.8, *E), (4, 299.8, *RP))
CASES = {
    "FR NH NE RP": (sweep(5, E, RP), REPLACED, 729),
    "NH NE RP FR": (IMMEDIATE, (), 315),
    "FR NE": ((), (), 108),
    "FR RP NE NH": (sweep(3, RP) + ((4, 299, *E), (5, 299, *H)), (), 675),
    "FR NH NE RP RP2": (sweep(5, E, RP) + ((6, 299, "RP", 2),), REPLACED, 753),
    "FR1 NE": (((3, 295, "feed", 1), (3, 295, *E)), (), 243),
    "FR NH NE": ((), REPLACED, 108),
    "FR NH RP": (sweep(4, H, RP), (), 648),
    "FR NH NE XQ": (sweep(5, E), REPLACED, 513),
    "FR NH": ((), (), 108),
    "FR NH PT NE": ((), ((1, 5, "NE"),), 108),
    "FR NH FR NE": ((), (), 108),
}


class ObservationOrder(unittest.TestCase):
    def check_listing(self, sequence, dialect, native=None):
        data = deck(sequence)
        run = simulate(data, dialect=dialect)
        text = run.listing if native is None else native
        report = read_report(text)
        expected, warnings, fields = CASES[sequence]
        actual = tuple(
            (t.card_number, t.frequency_mhz, t.kind, len(t.rows))
            for t in report.tables
            if t.kind in ("feed", "NE", "NH", "RP")
        )
        self.assertEqual(actual, expected)
        self.assertEqual(report.near_replacements, warnings)
        self.assertEqual(report.geometry_only_jobs, set() if expected else {1})
        score = compare(
            text, run.listing, deck=data, reference_files={}, candidate_files=run.artifacts
        )
        self.assertTrue(score.passed, score.note)
        self.assertEqual((score.printed_fields, score.different_fields), (fields, 0))
        if not expected:
            self.assertEqual(run.actions, ())
            self.assertEqual(score.worst, {})
            self.assertEqual([t.kind for t in report.tables], ["segment"])

    def test_execution_order(self):
        for dialect in PROFILES:
            for sequence in CASES:
                with self.subTest(dialect=dialect, sequence=sequence):
                    self.check_listing(sequence, dialect)

    def test_only_deferred_requests_can_finish_without_a_solve(self):
        for sequence in ("NH", "FR1 NE", "FR FR1 NE", "FR NE RP", "FR NH XQ", "NH FR NE"):
            with self.subTest(sequence=sequence):
                data = deck(sequence)
                text = simulate(data).listing
                start = text.index("- - - - - - FREQUENCY - - - - - -")
                missing = text[:start] + "\n" + text[text.index(" ***** DATA CARD", start) :]
                with self.assertRaises(ValueError):
                    read_report(missing)
                self.assertFalse(compare(missing, missing, deck=data).passed)

    def test_nx_resets_pending_sweep_and_requires_each_job(self):
        data = deck("FR NH")[:-3] + b"NX\n" + deck("NE")[:-3] + b"NX\n" + deck("FR NE")
        text = simulate(data).listing
        self.assertEqual(read_report(text).geometry_only_jobs, {1, 3})
        self.assertTrue(compare(text, text, deck=data).passed)
        # The second job solved. Its feed cannot also satisfy a trigger in the third.
        invalid = "FR   0     1".join(text.rsplit("FR   0     3", 1))
        with self.assertRaises(ValueError):
            read_report(invalid)

    def test_deferred_listing_still_requires_complete_output(self):
        data = deck("FR NH NE")
        text = simulate(data).listing
        missing_warning = "\n".join(
            line
            for line in text.split("\n")
            if "WHEN MULTIPLE" not in line and "LAST CARD" not in line
        )
        for invalid in (
            text.split(" RUN TIME =")[0],
            missing_warning,
            text.replace("LAST CARD READ IS USED", "truncated warning"),
            text.replace("   FR ", "   EX "),
            text.replace("  0.22222", "  invalid"),
            text.replace("TOTAL SEGMENTS USED=    9", "TOTAL SEGMENTS USED=    8"),
            "\n".join(line for line in text.split("\n") if "   0.22222" not in line),
        ):
            with self.subTest(tail=invalid[-250:]):
                self.assertNotEqual(invalid, text)
                self.assertFalse(compare(invalid, invalid, deck=data).passed)
        self.assertFalse(compare(text, missing_warning, deck=data).passed)
        self.assertFalse(compare(text, text, deck=deck("FR NH NE RP")).passed)
        premature = simulate(deck("FR1 NE")).listing.replace("FR   0     1", "FR   0     3")
        with self.assertRaises(ValueError):
            read_report(premature)
        with self.assertRaises(ValueError):
            read_report(simulate(deck("FR NE")).listing.replace("   NE ", "   WG "))

    @unittest.skipUnless(NATIVE, "requires both pinned Fortran builds")
    def test_native_orders(self):
        key = sha(b"".join(deck(sequence) for sequence in CASES))
        if key != "4289b1412c7b72ece3d4440b2b70ec06276e450ef8e9207013b37de324f96c1c":
            raise driver.Guarded("review observation controls before invoking Fortran")
        for dialect, (binary, profile) in PROFILES.items():
            exe = (Path(NATIVE) / binary).resolve()
            manifest = Path(driver.__file__).parents[1] / profile / "build.json"
            pin = json.loads(manifest.read_text("ascii"))["executables"][exe.name]
            if digest(exe) != pin["sha256"]:
                raise driver.Guarded(f"unexpected executable {exe}")
            fixed = dialect == "fixed-bz"
            for sequence in CASES:
                with self.subTest(dialect=dialect, sequence=sequence), TemporaryDirectory() as tmp:
                    work = Path(tmp)
                    data = deck(sequence)
                    (work / "case.nec").write_bytes(data)
                    driver.invoke(exe, data if fixed else driver.INPUT, work, timeout=5)
                    self.assertEqual((work / f"{exe.name}.stderr").read_bytes(), b"")
                    text = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
                    self.check_listing(sequence, dialect, text)
