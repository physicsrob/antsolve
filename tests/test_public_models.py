"""Offline checks of public inputs, source identity and recorded observations."""

import io
import os
import tarfile
import unittest
from collections import Counter
from decimal import Decimal
from pathlib import Path

from compatibility.models.acquire import external, members, originals
from compatibility.models.corpus import (
    GEOMETRY,
    HERE,
    baseline,
    credits,
    fingerprint,
    historical_free,
    records,
    sha,
    sun4,
    table,
    wrapped,
)
from compatibility.models.observations import compare, numeric_body, observed, shape


def deck(name):
    return (HERE / "free" / f"{name}.nec").read_bytes()


def fixed_records(data):
    """Independent fixed-field split, including column 81 for GW."""
    output = []
    for line in data.decode("ascii").splitlines():
        key, rest = line[:2], line[2:]
        if key == "CE":
            continue
        ints = [4, 5] if key in GEOMETRY else [3, 5, 5, 5]
        fields = []
        for i, width in enumerate(ints + [10] * (7 if key in GEOMETRY else 6)):
            if not rest:
                break
            part, rest = rest[:width], rest[width:]
            if len(part) != width or (i >= len(ints) and "." not in part):
                raise AssertionError(f"truncation or implied decimal in {line}")
            fields.append(Decimal(part))
        if rest:
            raise AssertionError(f"extra fixed fields in {line}")
        output.append((key, *fields))
    return output


class PublicCases(unittest.TestCase):
    def test_identity_and_both_serializations(self):
        cases = table("cases.tsv")
        self.assertEqual(len(cases), 39)
        self.assertEqual(sum(int(c["jobs"]) for c in cases), 44)
        self.assertEqual(
            Counter(c["source_form"] for c in cases), {"manual": 7, "original": 26, "wrapped": 6}
        )
        self.assertEqual({c["name"] for c in cases}, {p.stem for p in (HERE / "free").glob("*.nec")})
        sources = table("sources.tsv")
        urls = {s["source"]: s["url"] for s in sources}
        self.assertEqual({c["source"] for c in cases} | {"xnec2c"}, {s["source"] for s in sources})
        for src in sources:
            self.assertRegex(src["sha256"], r"^[a-f0-9]{64}$")
            self.assertTrue(src["url"].startswith("https://") and src["reuse"] and src["credit"])
        for case in cases:
            with self.subTest(name=case["name"]):
                name = case["name"]
                free = historical_free(name)
                self.assertEqual(deck(name), credits()[name].encode("ascii") + free)
                self.assertIn("CM " + urls[case["source"]], credits()[name])
                self.assertLess(max(map(len, deck(name).splitlines())), 80)
                fixed = sun4(free)
                self.assertEqual(sha(free), case["free_sha256"])
                self.assertEqual(sha(fixed), case["sun4_sha256"])
                self.assertEqual(fixed_records(fixed), records(free))
                self.assertEqual(fingerprint(records(free)), case["records_sha256"])
                self.assertEqual(sorted({r[0] for r in records(free)}), case["cards"].split())
                self.assertEqual(free.count(b"NX\n") + 1, int(case["jobs"]))
                self.assertEqual(free.count(b"CE "), int(case["jobs"]))
                self.assertEqual(bool(case["original_sha256"]), case["source_form"] == "original")
                self.assertLess(max(map(len, free.splitlines())), 80)

    def test_deduplication_includes_nested_guide_job(self):
        old = {fingerprint(records(p.read_bytes())): p.name for p in baseline()}
        self.assertEqual(len(old), 92)
        whole = [r["records_sha256"] for r in table("cases.tsv") + table("external.tsv")]
        self.assertEqual(len(set(whole)), 39 + 75)
        self.assertFalse(set(old).intersection(whole))
        jobs = []
        for case in table("cases.tsv"):
            for piece in deck(case["name"]).split(b"NX\n"):
                unit = piece if piece.endswith(b"EN\n") else piece + b"EN\n"
                jobs.append(fingerprint(records(unit)))
        self.assertEqual(len(set(jobs)), 44)
        self.assertEqual([old[h] for h in jobs if h in old], ["example1_free.nec"])

    def test_signatures_and_wrapped_reals(self):
        source = b"ignored\nGW 1 3 -1.0 2 3 4 5 6\n  0.01\nGE\nEN\n"
        result = wrapped(source, "2-5")
        self.assertEqual(
            fingerprint(result),
            fingerprint(records(b"CE new\nGW 01,3,-1.,2.,3.,4.,5.,6.,1E-2\nGE 0 0\nEN\n")),
        )
        self.assertNotEqual(fingerprint(result), fingerprint(records(b"GW 1 3 -1 2 3 4 5 6 0.001\nGE\nEN\n")))
        for invalid in (b"EX 1,,3\nEN\n", b"GW 0 7 nan\nEN\n", b"GE\n"):
            with self.assertRaises(ValueError):
                records(invalid)

    def test_external_is_a_separate_source_holdout(self):
        rows = table("external.tsv")
        self.assertEqual(len({r["family"] for r in rows}), 19)
        self.assertEqual(Counter(r["max_columns"] for r in rows), {"105": 19, "106": 56})
        self.assertEqual(sum(int(r["csv_rows"]) for r in rows), 3175)
        self.assertEqual(sum("ZO" in r["cards"].split() for r in rows), 8)
        self.assertEqual(len({r["input_sha256"] for r in rows}), 75)
        self.assertEqual(len({r["csv_sha256"] for r in rows}), 75)
        self.assertFalse({r["name"] for r in rows} & {r["name"] for r in table("evidence/runs.tsv")})

    def test_select_only_regular_archive_members(self):
        stream = io.BytesIO()
        with tarfile.open(fileobj=stream, mode="w") as tar:
            member = tarfile.TarInfo("./ok.nec")
            member.size = 3
            tar.addfile(member, io.BytesIO(b"EN\n"))
            symlink = tarfile.TarInfo("link.nec")
            symlink.type = tarfile.SYMTYPE
            symlink.linkname = "../outside"
            tar.addfile(symlink)
        self.assertEqual(members(stream.getvalue(), {"ok.nec"}), {"ok.nec": b"EN\n"})
        for invalid in ("link.nec", "missing.nec"):
            with self.assertRaises(ValueError):
                members(stream.getvalue(), {invalid})

    @unittest.skipUnless(os.getenv("NEC_MODEL_CACHE"), "set NEC_MODEL_CACHE to verify external files")
    def test_downloads_against_content_and_catalog(self):
        cache = Path(os.environ["NEC_MODEL_CACHE"])
        self.assertEqual(len(originals(cache)), 26)
        self.assertEqual(len(external(cache)), 150)


class PublicEvidence(unittest.TestCase):
    def test_raw_pairs_and_differential_scope(self):
        cases = table("cases.tsv")
        rows = table("evidence/runs.tsv")
        self.assertEqual(len(rows), 179)
        by = {(r["name"], r["variant"]): r for r in rows}
        self.assertEqual(len(by), len(rows))
        self.assertEqual(
            Counter(r["status"] for r in rows),
            {"complete": 173, "nx-reopen": 3, "guarded-network": 2, "nonfinite": 1},
        )
        self.assertEqual(by["guide01-04-3", "split"]["status"], "nonfinite")
        for case in cases:
            name, cards = case["name"], set(case["cards"].split())
            for norm, raw in (("dx", "dx-raw"), ("free", "original")):
                self.assertEqual(by[name, norm]["input_sha256"], case["free_sha256"])
                self.assertEqual(by[name, norm]["status"], "complete")
                if case["original_sha256"]:
                    self.assertEqual(by[name, raw]["input_sha256"], case["original_sha256"])
                    self.assertEqual(by[name, raw]["body_sha256"], by[name, norm]["body_sha256"])
            self.assertEqual(by[name, "sun4"]["input_sha256"], case["sun4_sha256"])
            self.assertEqual(
                by[name, "free"]["body_sha256"] != by[name, "dx"]["body_sha256"],
                bool(cards.intersection({"SM", "SP"})),
            )
        self.assertEqual(by["guide01-04", "dx"]["segments_patches"], "7/0|8/0|9/0|8/12")
        self.assertEqual(by["guide09", "dx"]["segments_patches"], "0/80")
        self.assertEqual(by["guide10", "dx"]["segments_patches"], "72/0|78/0")

    def test_published_results(self):
        published = {r["id"]: r for r in table("published.tsv")}
        checks = table("evidence/comparisons.tsv")
        self.assertEqual(len(published), 26)
        self.assertEqual(Counter(c["id"] for c in checks), {key: 3 for key in published})
        failures = Counter()
        for check in checks:
            item = published[check["id"]]
            target = complex(float(item["value"]), float(item["imag"]) if item["imag"] != "-" else 0)
            measured = complex(float(check["observed"]), float(check["imag"] or 0))
            if (check["id"], check["variant"]) == ("3-receive", "split"):
                expected = "wrong_segment_0"
                self.assertEqual((measured, check["error"]), (0, ""))
            elif measured.real == -999.99:
                expected = "floor"
                self.assertEqual(check["error"], "")
            else:
                db = item["metric"].endswith("_dB")
                error = abs(measured - target) / (1 if db else abs(target))
                self.assertAlmostEqual(float(check["error"]), error, delta=1e-6 * abs(error))
                expected = "review" if error > (0.05 if db else 0.001) else "within"
            self.assertEqual(check["status"], expected)
            if expected != "within":
                failures[check["variant"]] += 1
        self.assertEqual(failures, {"free": 8, "split": 2})
        self.assertEqual(sum(c["variant"] == "dx" for c in checks), 26)

    def test_receiving_factor_requires_the_right_segment(self):
        item = next(item for item in table("published.tsv") if item["id"] == "3-receive")
        report = (
            "NORMALIZED RECEIVING PATTERN\n NORMALIZATION FACTOR= 3.2766E-02\n"
            " SEGMENT NO.=    5\n\n THETA   PHI\n"
        )
        self.assertEqual(compare(report, item)[-1], "within")
        wrong = report.replace("NO.=    5", "NO.=    0")
        self.assertEqual(compare(wrong, item), (0.032766, "", "", "wrong_segment_0"))
        with self.assertRaisesRegex(ValueError, "receiving segment"):
            observed(wrong, item)
        with self.assertRaises(ValueError):
            observed(report.replace(" SEGMENT NO.=    5", "") + " SEGMENT NO.=    5\n", item)

    def test_report_guards_and_selected_values(self):
        report = (
            "header\nSTRUCTURE SPECIFICATION\n TOTAL SEGMENTS USED= 0\n TOTAL PATCHES USED= 80\n"
            " FILL= 3.2\nRADIATION PATTERNS\n THETA PHI\n -90.00 0.00 7.86 -999.99 7.86\n\n"
            " ***** DATA CARD NO. 11 EN 0\n RUN TIME = 0.123\n"
        )
        item = next(item for item in table("published.tsv") if item["id"] == "9-forward")
        self.assertEqual(compare(report, item)[-1], "within")
        self.assertEqual(compare(report.replace("7.86", "-999.99"), item)[-1], "floor")
        self.assertEqual(shape(report, 1), "0/80")
        self.assertEqual(numeric_body(report), numeric_body(report.replace("3.2", "5.1")))
        self.assertNotEqual(numeric_body(report), numeric_body(report.replace("7.86", "7.85")))
        for text in (report.partition(" RUN TIME")[0], report.replace("EN 0", "NX 0")):
            with self.assertRaises(ValueError):
                shape(text, 1)
