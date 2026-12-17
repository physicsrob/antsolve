"""Offline checks of the 1981 input study. No PDFs, downloads or compiler required."""

import csv
import json
import struct
import unittest

from compatibility.fortran import build
from compatibility.lineage import cards, ground, replay, restore, scan


def table(name):
    with (replay.EVIDENCE / name).open(encoding="ascii", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


class PrintedInputs(unittest.TestCase):
    def test_cards_and_ground_record(self):
        decks = list(cards.guides())  # Checks bytes, column parsing and independent free records.
        self.assertEqual([jobs for _, jobs, *_ in decks], [4, 1, 1, 2, 1, 2])
        self.assertEqual(set(scan.GRID), {p for p, _ in cards.PRINTED.values()})
        self.assertEqual([n for n, _, _, fixed, ink in decks if fixed != ink], ["guide05"])
        _, _, _, signed, ink = decks[1]
        self.assertEqual(ink.splitlines()[22], cards.AMBIGUOUS)
        self.assertEqual(signed.splitlines()[22], cards.ECHO)
        self.assertEqual(sum(a != b for a, b in zip(signed, ink, strict=True)), 1)
        lines = [
            l for *_, data in decks for l in data.splitlines() if not l.startswith(cards.COMMENTS)
        ]
        self.assertEqual(len(lines), 155)
        self.assertEqual(sum(len(l.replace(b" ", b"")) for l in lines), 2432)
        self.assertIn(b"GR0,6,", lines)
        for name in ("trailing", "exponent", "implicit"):
            with self.assertRaises(ValueError):
                list(cards.fixed_records(cards.probes()[name]))

    def test_printed_somnec_samples(self):
        samples = dict(ground.samples())
        self.assertEqual(len(samples), 60)
        self.assertEqual(samples[0], ("-2.74856E+01", "-9.85744E+01"))
        self.assertEqual(samples[440 + 17 * 4 + 1], ("-2.51062E+01", "-8.68907E+01"))
        # Exercise the same Fortran record marker, array order and rounding as in the replay.
        payload = bytearray(1068 * 16)
        for index, values in samples.items():
            struct.pack_into("=dd", payload, index * 16, *map(float, values))
        payload += struct.pack("=dd", 4.0, -0.001 * 299.8 / 10 * 59.96)
        payload += bytes(12 * 8) + struct.pack("=6i", 11, 17, 9, 10, 5, 8)
        marker = struct.pack("=i", len(payload))
        ground.verify(marker + payload + marker)
        struct.pack_into("=d", payload, 0, -27.49)
        with self.assertRaisesRegex(ValueError, "ground sample 0"):
            ground.verify(marker + payload + marker)

    def test_only_reader_lines_changed(self):
        record = json.loads((replay.EVIDENCE / "build.json").read_text())
        self.assertEqual(record["parent_build_sha256"], build.digest(restore.REFERENCE))
        parent = json.loads(restore.REFERENCE.read_text())
        self.assertEqual(len(record["readers"]), 4)
        for name, info in record["readers"].items():
            port, reader = name.split("-")
            include = parent["executables"][port]["include"]
            self.assertEqual(
                info["before_sha256"], parent["sources"][info["source"]]["build_sha256"]
            )
            self.assertEqual(info["include_sha256"], parent["sources"][include]["build_sha256"])
            expected = restore.READS[port] + (restore.FORMATS[port] if reader == "bz" else [])
            self.assertEqual(info["changed_lines"], sorted(expected))
            with self.assertRaisesRegex(ValueError, "edit locations"):
                restore.restore(b"      END\n", port, reader == "bz")


class HistoricalReplay(unittest.TestCase):
    def test_complete_listings(self):
        rows = table("guides.tsv")
        by_run = {(row["program"], row["name"]): row for row in rows}
        self.assertEqual(len(by_run), 38)
        self.assertEqual({row["status"] for row in rows}, {"0"})
        for name, jobs, free, fixed, ink in cards.guides():
            for port in restore.PORTS:
                baseline = by_run[port, name]
                self.assertEqual(build.sha(free), baseline["input_sha256"])
                self.assertEqual(len(baseline["segments_patches"].split("|")), jobs)
                for reader in ("-i3", "-bz"):
                    row = by_run[port + reader, name]
                    self.assertEqual(row["input_sha256"], build.sha(fixed))
                    self.assertEqual(row["listing_sha256"], baseline["listing_sha256"])
                if ink != fixed:
                    row = by_run[port + "-i3", name + "-positive"]
                    self.assertEqual(row["input_sha256"], build.sha(ink))
                    self.assertNotEqual(row["listing_sha256"], baseline["listing_sha256"])
        grids = {row["grid_sha256"] for row in rows if row["name"] == "guide10"}
        self.assertEqual(len(grids), 1)
        self.assertNotIn("-", grids)

    def test_1981_precision_and_negative_controls(self):
        points = {p["id"]: p for p in cards.checkpoints()}
        self.assertEqual(len(points), 26)
        rows = table("comparisons.tsv")
        self.assertEqual(len(rows), 54)
        for port in restore.PORTS:
            measurements = [r for r in rows if r["program"] == port + "-i3"]
            (control,) = (r for r in measurements if r["name"] == "guide05-positive")
            self.assertEqual(
                (control["observed"], control["observed_imag"]), ("95.4462", "-59.2937")
            )
            values = {r["id"]: r for r in measurements if r is not control}
            self.assertEqual(values.keys(), points.keys())
            for key, p in points.items():
                r = values[key]
                self.assertEqual(p["source"], "guide81")
                self.assertEqual(
                    (r["page"], r["expected"], r["expected_imag"]),
                    (p["page"], p["value"], p["imag"]),
                )
            failures = {k for k, r in values.items() if r["verdict"] != "within"}
            if port == "nec2dx":
                self.assertFalse(failures)
                self.assertEqual({r["error"] for r in values.values()}, {"0"})
            else:
                self.assertEqual(failures, {k for k in points if k.startswith(("4-", "6-", "9-"))})
                self.assertEqual(values["9-forward"]["verdict"], "floor")

    def test_widening_and_numeric_fields(self):
        rows = table("probes.tsv")
        by_run = {(r["program"], r["name"]): r for r in rows}
        self.assertEqual(len(by_run), 61)
        for program, name, deck in replay.probe_inputs():
            row = by_run[program, name]
            self.assertEqual(build.sha(deck), row["input_sha256"])
            fail = (program, name) == ("nec81", "minus")
            self.assertEqual(row["status"], "2" if fail else "0")
            expanded = (name == "trailing" and program.endswith("-bz")) or (program, name) == (
                "nec81",
                "zero",
            )
            shape = "-" if fail else "0/1" if name == "sc" else "70/0" if expanded else "7/0"
            self.assertEqual(row["segments_patches"], shape)

        def listing(program, name):
            return by_run[program, name]["listing_sha256"]

        self.assertEqual(listing("nec81", "zero-adapted"), listing("nec81", "base"))
        for port in restore.PORTS:
            free = by_run[port, "implicit"]
            self.assertEqual((free["x1_m"], free["volts"]), ("1.00000", "1.0"))
            self.assertEqual(listing(port, "implicit"), listing(port, "explicit-unit"))
            for reader in ("-i3", "-bz"):
                program = port + reader
                fixed = by_run[program, "implicit"]
                self.assertEqual((fixed["x1_m"], fixed["volts"]), ("0.00001", "0.001"))
                self.assertAlmostEqual(float(free["amps"]) / float(fixed["amps"]), 1000)
                self.assertEqual(listing(program, "implicit"), listing(port, "explicit-small"))
                voltage = 1e10 if reader == "-bz" else 10
                self.assertEqual(float(by_run[program, "exponent"]["volts"]), voltage)
                for case in ("gc", "sc"):
                    self.assertEqual(listing(program, case), listing(port, case))


if __name__ == "__main__":
    unittest.main()
