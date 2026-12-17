"""Offline checks for both shareable kits. No compiler or scientific stack needed."""

import csv
import io
import json
from collections import Counter
import unittest
from zipfile import ZipFile

from compatibility.lineage.cards import fixed_records
from compatibility.models.corpus import fingerprint, records
from compatibility.smoke import check, fixed, kit


class SmokeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.csv_data = (kit.HERE / "expected.csv").read_bytes()
        cls.events = list(csv.DictReader(io.StringIO(cls.csv_data.decode("ascii"))))
        cls.cases = list(kit.cases())

    def test_deterministic_and_self_contained(self):
        raw = (kit.HERE / kit.ARCHIVE).read_bytes()
        self.assertEqual(kit.package(self.csv_data), raw)
        with ZipFile(io.BytesIO(raw)) as archive:
            expected = {"expected.csv", "README.md", "check.py", "reference.json"}
            expected.update(f"decks/{name}.nec" for name, _, _ in self.cases)
            self.assertEqual(len(self.cases), 12)
            self.assertEqual(len(archive.namelist()), 17)
            self.assertEqual(set(archive.namelist()), expected | {"SHA256SUMS"})
            manifest = archive.read("SHA256SUMS").decode("ascii").splitlines()
            self.assertEqual(
                manifest, [f"{kit.sha(archive.read(k))}  {k}" for k in sorted(expected)]
            )
            reference = json.loads(archive.read("reference.json"))
            self.assertEqual(set(reference["executables"]), {"nec2dx", "somnec2d"})
            for name, data, row in self.cases:
                self.assertEqual(archive.read(f"decks/{name}.nec"), data)
                self.assertEqual(kit.sha(data), row["original_sha256"])
                run = reference["runs"][name]
                self.assertEqual(run["untimed_listing_sha256"], row["listing_sha256"])
                self.assertEqual(run["grid_sha256"] is not None, name == "horizontal_g2")

    def test_recovered_kit_has_the_same_numerical_inputs(self):
        raw = (kit.HERE / fixed.ARCHIVE).read_bytes()
        self.assertEqual(fixed.package(self.csv_data), raw)
        with ZipFile(io.BytesIO(raw)) as archive:
            self.assertEqual(len(archive.namelist()), 18)
            manifest = archive.read("SHA256SUMS").decode("ascii").splitlines()
            files = sorted(set(archive.namelist()) - {"SHA256SUMS"})
            self.assertEqual(manifest, [f"{kit.sha(archive.read(k))}  {k}" for k in files])
            reference = json.loads(archive.read("reference.json"))
            self.assertEqual(set(reference["executables"]), {"nec", "somnec"})
            self.assertEqual(archive.read("somnec.in"), b"      13.0     0.005      7.15    0\n")
            self.assertEqual(archive.read("expected.csv"), self.csv_data)
            self.assertEqual(archive.read("check.py"), (kit.HERE / "check.py").read_bytes())
            for (name, data, row), (other, free, _) in zip(fixed.cases(), self.cases, strict=True):
                with self.subTest(case=name):
                    self.assertEqual(name, other)
                    self.assertEqual(archive.read(f"decks/{name}.nec"), data)
                    self.assertNotEqual(data, free)
                    self.assertEqual(fingerprint(fixed_records(data)), fingerprint(records(free)))
                    run = reference["runs"][name]
                    self.assertEqual(run["input_sha256"], kit.sha(data))
                    self.assertEqual(run["untimed_listing_sha256"], row["printed_sha256"])

    def test_selected_numbers_against_pilot(self):
        self.assertEqual(
            Counter(e["event"] for e in self.events), {"frequency": 21, "feed": 22, "RP": 16}
        )
        for name, _, reference in self.cases:
            with self.subTest(case=name):
                events = [e for e in self.events if e["case"] == name]
                labels = [e["printed_MHz"] for e in events if e["event"] == "frequency"]
                self.assertEqual(labels, reference["frequencies_MHz"].split())
                feeds = [
                    " ".join(e[k] for k in ("tag", "absolute_segment", "R_ohm", "X_ohm"))
                    for e in events
                    if e["event"] == "feed"
                ]
                self.assertEqual(feeds, reference["port_tag_segment_R_X"].split(" | "))
                for column, source in [
                    ("printed_MHz", "pattern_MHz"),
                    ("directions", "rows_per_pattern"),
                    ("zenith_dBi", "zenith_dBi"),
                    ("theta90_phi0_dBi", "theta90_phi0_dBi"),
                    ("peak_dBi", "peak_dBi"),
                ]:
                    values = [e[column] for e in events if e["event"] == "RP"]
                    self.assertEqual(values, reference[source].split())

    def test_order_and_trigger_are_distinct(self):
        xq = [("frequency", "XQ"), ("feed", "XQ")] * 3
        rp = [("frequency", "RP"), ("feed", "RP"), ("RP", "RP")] * 3
        for name, expected in (
            ("fr_rp", rp),
            ("fr_xq_rp", xq + [("RP", "RP")]),
            ("fr_xq_fr_rp", xq + rp),
        ):
            actual = [(e["event"], e["trigger"]) for e in self.events if e["case"] == name]
            self.assertEqual(actual, expected)

    def test_standalone_checker_guards(self):
        # A synthetic single-frequency excerpt covers adjacent +R and -X fields.
        rows = [
            " ***** DATA CARD NO.  3   RP 0",
            " FREQUENCY= 2.0000E+02 MHZ",
            " - - - ANTENNA INPUT PARAMETERS - - -",
            "",
            " IMPEDANCE (OHMS)",
            "",
            ("     1    11".ljust(60) + " 2.70760E+01-2.93384E+02").ljust(120),
            "",
            " - - - RADIATION PATTERNS - - -",
            "",
            " POWER GAINS",
            " TOTAL",
            "",
            *(
                f"{45*i:8.2f}{0:9.2f}{'':19}{g:8.2f}".ljust(120)
                for i, g in enumerate((-999.99, -1.53, 1.93, -1.53, -999.99))
            ),
            " ***** DATA CARD NO.  4   EN 0",
            " RUN TIME = 0.01",
        ]
        sample = "\n".join(rows)
        first = [r for r in self.events if r["case"] == "fr_rp"][:3]
        check.compare(first, sample)
        for before, after in (
            ("-2.93384", " 2.93384"),
            ("2.0000E", "3.0000E"),
            ("45.00", "46.00"),
            (" RP 0", " XQ 0"),
            (" EN 0", " NX 0"),
            (" RUN TIME", " STOP"),
            ("1.93", "2.93"),
            ("1.93", " NaN"),
            ("IMPEDANCE (OHMS)", "ADMITTANCE (MHOS)"),
            ("POWER GAINS", "DIRECTIVE GAINS"),
        ):
            altered = sample.replace(before, after)
            self.assertNotEqual(altered, sample)
            with self.subTest(field=before), self.assertRaises(ValueError):
                check.compare(first, altered)


if __name__ == "__main__":
    unittest.main()
