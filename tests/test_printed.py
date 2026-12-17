"""Offline invariants for the January 1981 reconstruction and published checks."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import struct
import tempfile
import unittest

from compatibility.fortran.build import digest
from compatibility.lineage import cards
from compatibility.printed import (
    HERE,
    LISTING,
    PDF,
    ROWS,
    SOURCES,
    SPLIT,
    blocks,
    glyphs,
    table,
    build,
    host,
    replay,
    scan,
)


def evidence(stem):
    return list(table("evidence/" + stem))


class PaperSource(unittest.TestCase):
    def test_numbering(self):
        groups = list(blocks())
        self.assertEqual(len(groups), 182)
        self.assertEqual(sorted(set(b.page for b in groups)), [b.page for b in groups])
        positions = []
        numbers = {}
        for b in groups:
            rows = numbers.setdefault(b.routine, [])
            self.assertEqual(b.number, len(rows) + 1)
            self.assertEqual(len(b.tag), 2)
            self.assertRegex(b.sha256, r"^[0-9a-f]{64}$")
            for row, number in b.addresses():
                rows.append(number)
                positions.append(row)
        self.assertEqual(positions, list(range(1, ROWS + 1)))
        self.assertEqual(len(numbers), 81)
        self.assertEqual(len(numbers["NEC"]), 910)
        self.assertEqual(sum(map(len, list(numbers.values())[:73])), SPLIT)
        self.assertEqual(next(b.row for b in groups if b.routine == "SOMNEC"), SPLIT + 1)
        self.assertEqual(len(numbers["TEST"]), host.TEST.stop - host.TEST.start)

    def test_calibration(self):
        samples = {i: x for i, x, _ in glyphs("font")}
        corrections = {i: x for i, x, _ in glyphs("corrections")}
        self.assertEqual(len(samples), 2248)
        self.assertEqual(len(corrections), 44)
        self.assertFalse(set(samples) & set(corrections))
        self.assertEqual(
            set(samples.values()), set(" 0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ*/-+=.,()'")
        )
        for _, expected, observed in glyphs("corrections"):
            self.assertNotEqual(expected, observed)

    def test_hash_gates(self):
        with tempfile.TemporaryDirectory() as tmp:
            wrong = Path(tmp) / "wrong.pdf"
            wrong.write_bytes(b"wrong")
            with self.assertRaisesRegex(ValueError, "Part II"):
                scan.extract(wrong, Path(tmp) / "missing")
            self.assertFalse((Path(tmp) / "missing").exists())
        with self.assertRaisesRegex(ValueError, "transcription"):
            host.native("nec", b"      END\n")
        with self.assertRaisesRegex(ValueError, "source lines"):
            scan.verify([])
        with self.assertRaisesRegex(ValueError, "margin"):
            scan.verify([" " * 85] * ROWS)

    def test_manifest(self):
        record = json.loads((HERE / "build.json").read_text())
        self.assertEqual((record["pdf_sha256"], record["listing_sha256"]), (PDF, LISTING))
        self.assertEqual(record["source_sha256"], SOURCES)
        for name, expected in record["calibration_sha256"].items():
            self.assertEqual(expected, digest(HERE / name))
        self.assertTrue(all(flag in record["flags"] for flag in build.HOST_FLAGS))
        entries = record["executables"]
        self.assertEqual(set(entries), set(build.TARGETS))
        for name, x in entries.items():
            self.assertEqual(x["common_bytes"]["ggrid"], 17248)
            self.assertEqual(x["warnings"], x["rank_warnings"])
            self.assertEqual(x["warnings"], 18 if name.startswith("nec") else 0)
        self.assertEqual(entries["nec"]["common_bytes"], build.BLOCKS)
        self.assertEqual(entries["nec-in-core"]["common_bytes"], dict(build.BLOCKS, cmb=1440000))
        self.assertEqual(entries["nec-gnu"]["common_bytes"], build.BLOCKS)
        self.assertEqual(len({x["sha256"] for x in entries.values()}), len(entries))


class HostChanges(unittest.TestCase):
    def test_hollerith(self):
        self.assertEqual(host.label_argument("     &Y,4HTEST,4)"), "     &Y,'TEST      ',4)")
        with self.assertRaises(ValueError):
            host.label_argument("     &Y,6HSTRING,5)")
        literal = "5HE12.4"
        text = f"FORMAT({literal},2E11.4,2(E12.4,F9.3))"
        expected = f"FORMAT({literal},1P,2E11.4,0P,2(1P,E12.4,0P,F9.3))"
        self.assertEqual(host.scaled(text), expected)
        with self.assertRaises(ValueError):
            host.scaled("FORMAT(9HAB)")

    def test_input_descriptors(self):
        for unit, label in (("nec", 136), ("somnec", 15)):
            line = f"{label:<6}FORMAT(3E10.3)"
            self.assertEqual(host.display(unit, [line]), [line])
            self.assertIn("1P,3E10.3,0P", host.display(unit, ["9     FORMAT(3E10.3)"])[0])

    def test_column_width(self):
        text = "17    FORMAT(1X," + "5E13.4," * 23 + "F11.5)"
        lines = host.wrap(text)
        self.assertTrue(all(len(row) == 72 for row in lines[:-1]))
        self.assertEqual(lines[0] + "".join(s[6:] for s in lines[1:]), text)
        self.assertTrue(all(s[:6] == "     &" for s in lines[1:]))


class ReconstructedRuns(unittest.TestCase):
    def test_published_numbers(self):
        expected = {r["id"]: r for r in cards.checkpoints()}
        self.assertEqual(len(expected), 26)
        rows = evidence("comparisons")
        self.assertEqual(len(rows), 53)
        for program, count in (("nec", 26), ("nec-gnu", 9)):
            checked = [r for r in rows if r["program"] == program and r["name"] in replay.CASES]
            self.assertEqual(Counter(r["id"] for r in checked), Counter(expected.keys()))
            self.assertEqual(sum(int(r["exact"]) for r in checked), count)
            for r in checked:
                ref = expected[r["id"]]
                self.assertEqual(
                    [ref[k] for k in ("page", "name", "metric", "value", "imag")],
                    [r[k] for k in ("page", "name", "metric", "expected", "expected_imag")],
                )

                def pair(real, imag):
                    return complex(float(real), 0 if imag == "-" else float(imag))

                equal = pair(r["expected"], r["expected_imag"]) == pair(
                    r["observed"], r["observed_imag"]
                )
                self.assertEqual(equal, bool(int(r["exact"])))
        (alt,) = [r for r in rows if r["name"].endswith("-positive")]
        self.assertEqual(
            (alt["observed"], alt["observed_imag"], alt["exact"]), ("95.4462", "-59.2937", "0")
        )

    def test_inputs_and_files(self):
        cases = {(r["program"], r["name"]): r for r in evidence("runs")}
        self.assertEqual(len(cases), 13)
        for name, jobs, _, fixed, ink in cards.guides():
            for program in ("nec", "nec-gnu"):
                r = cases[program, name]
                self.assertEqual(sha256(fixed).hexdigest(), r["input_sha256"])
                self.assertEqual(jobs, len(r["segments_patches"].split("|")))
            if ink != fixed:
                self.assertEqual(
                    sha256(ink).hexdigest(), cases["nec", name + "-positive"]["input_sha256"]
                )
        summaries = {}
        for f in evidence("files"):
            summaries.setdefault((f["program"], f["name"]), {})[int(f["unit"])] = (
                int(f["records"]),
                int(f["bytes"]),
                f["sha256"],
            )
        for case in ("guide05", "guide06", "guide10"):
            self.assertEqual(summaries["nec", case], summaries["nec-gnu", case])
        for case, count, size in (
            ("guide05", 4, 124832),
            ("guide06", 8, 247872),
            ("trailing", 3, 94104),
        ):
            matrices = summaries["nec", case]
            self.assertEqual(set(matrices), {11, 12, 13, 14})
            self.assertEqual({r[:2] for r in matrices.values()}, {(count, size)})
        self.assertEqual(summaries["nec", "guide10"][20][:2], (11, 39360))
        self.assertEqual(summaries["nec", "guide10"][21][:2], (1, 17256))
        self.assertEqual(len(replay.SOIL.rstrip(b"\n")), 35)
        self.assertEqual(replay.SOIL.split(), [b"4.", b".001", b"10.", b"1"])

    def test_record_guards(self):
        one = struct.pack("<i", 3) + b"abc" + struct.pack("<i", 3)
        self.assertEqual(list(replay.records(one * 2)), [b"abc", b"abc"])
        for bad in [one[:-1], one + b"X", one[:-4] + struct.pack("<i", 4), b"\xff" * 8]:
            with self.assertRaises(ValueError):
                list(replay.records(bad))
        for bad in [bytes(17224), bytes(17248)]:
            with self.assertRaises(ValueError):
                replay.verify_grid(bad)

    def test_reader_controls(self):
        rows = {r["name"]: r for r in evidence("probes")}
        self.assertEqual(set(rows), set(cards.probes()))
        for name, data in cards.probes().items():
            self.assertEqual(rows[name]["input_sha256"], sha256(data).hexdigest())
        self.assertEqual(rows["trailing"]["segments_patches"], "70/0")
        self.assertEqual(rows["sc"]["segments_patches"], "0/1")
        self.assertEqual(rows["gc"]["segments_patches"], "7/0")
        self.assertEqual(float(rows["exponent"]["volts"]), 1.0e10)
        self.assertEqual(float(rows["implicit"]["volts"]), 0.001)
        # The geometry echo retains a negative sign on -0.00000.
        self.assertNotEqual(rows["base"]["listing_sha256"], rows["minus"]["listing_sha256"])
        for field in ("amps", "amps_imag", "ohms", "ohms_imag"):
            self.assertEqual(rows["base"][field], rows["minus"][field])
        for x, y in (("zero", "base"), ("implicit", "explicit-small")):
            self.assertEqual(rows[x]["listing_sha256"], rows[y]["listing_sha256"])
