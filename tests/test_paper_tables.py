import csv
from decimal import Decimal
import unittest

from compatibility.paper_tables import FIELDS, FORMATS, HERE, numbers, paper, records
from compatibility.paper_tables import compare, diagnose


def evidence(name):
    with (HERE / "evidence" / f"{name}.tsv").open(encoding="ascii") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def line(kind, tokens):
    ends = FORMATS[kind][2]
    return "".join(s.rjust(b - a) for s, a, b in zip(tokens, (0,) + ends[:-1], ends, strict=True))


class GuideTables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = paper()

    def test_audited_scan_locations(self):
        self.assertEqual(len(self.rows), 990)
        self.assertEqual(len({r.page for r in self.rows}), 35)
        self.assertEqual(len({r.key[:2] for r in self.rows}), 60)
        self.assertEqual({r.example for r in self.rows}, set(range(1, 11)))
        self.assertEqual(len({r.key for r in self.rows}), 990)
        self.assertEqual(len({(r.page, r.scan_y) for r in self.rows}), 990)
        self.assertEqual(sum(len(r.values) for r in self.rows), 11055)
        self.assertEqual(sum(r.values.count("?") for r in self.rows), 17)
        self.assertEqual(
            sum(r.kind == "pattern" and r.values[4] == "-999.99" for r in self.rows), 18
        )
        for kind, names in FIELDS.items():
            self.assertEqual(len(names), len(FORMATS[kind][2]))
            self.assertEqual(len(names), len(set(names)))

    def test_discontinuity_marker_and_touching_numbers(self):
        original = next(r for r in self.rows if r.example == 2 and r.kind == "feed")
        s = line("feed", original.values)
        self.assertIn("E+01-", s)
        marked = s[:6] + " *   5" + s[12:]
        self.assertEqual(numbers("feed", marked), original.values)
        with self.assertRaises(ValueError):
            numbers("feed", marked[:-1])
        with self.assertRaises(ValueError):
            numbers("feed", marked[:12] + "*" * 12 + marked[24:])

    def test_unknown_never_scores_or_masks_other_differences(self):
        row = next(r for r in self.rows if "?" in r.values)
        v = list(row.values)
        u = v.index("?")
        v[u] = "-1.00E+03"
        v[9] = "0.0"
        self.assertNotEqual(u, 9)
        totals, deltas, _, _ = compare.compare("test", [row], [(row.key, v)])
        self.assertEqual(sum(r["compared"] for r in totals), len(v) - 1)
        self.assertEqual(len(deltas), 1)
        self.assertEqual(deltas[0]["field"], "I_phase")
        with self.assertRaises(ValueError):
            compare.compare("test", [row], [])
        with self.assertRaises(ValueError):
            compare.compare("test", [row], [(self.rows[0].key, v)])

    def test_numeric_zero_and_signed_angles(self):
        row = next(r for r in self.rows if r.kind == "pattern" and r.values[6] == "90.00")
        v = ["0.0000" if s == "0." else s for s in row.values]
        v[6] = "-90.00"
        _, deltas, _, _ = compare.compare("test", [row], [(row.key, v)])
        self.assertEqual([r["field"] for r in deltas], ["tilt"])
        self.assertEqual(compare.delta(Decimal("7.86"), Decimal("-999.99")), "null")
        self.assertEqual(compare.delta(Decimal("-4.21"), Decimal("-4.20")), "0.01")

    def test_patch_indices_and_section_end(self):
        r = next(r for r in self.rows if r.kind == "patch")
        heading = "- - - - SURFACE PATCH CURRENTS - - - -\n" + "\n" * 7
        data = line("patch", r.values)
        text = heading + "    1\n" + data + "\n\n"
        self.assertEqual(list(records(text, 4)), [((4, 1, "patch", 1), r.values)])
        for altered in [
            text.replace("    1\n", "    2\n"),
            text.rstrip() + "\n",
            text.rstrip() + "\n    2\n\n",
        ]:
            with self.assertRaises(ValueError):
                list(records(altered, 4))

    def test_only_the_gain_may_be_widened(self):
        line = " " * 36 + "   -4.20" + " " * 76 + "\n"
        wide = " " * 36 + "    -4.20483121330" + " " * 76 + "\n"
        self.assertEqual(diagnose.extract(line, wide), [Decimal("-4.20483121330")])
        for bad in ("X" + wide[1:], wide.replace("204831", "207831"), wide + "\n"):
            with self.assertRaises(ValueError):
                diagnose.extract(line, bad)

    def test_scored_fields_by_build(self):
        for report in evidence("totals"):
            rows = [r for r in evidence("fields") if r["program"] == report["program"]]
            self.assertEqual(len(rows), sum(map(len, FIELDS.values())))
            self.assertEqual(sum(int(r["unknown"]) for r in rows), 17)
            self.assertEqual(sum(int(r["compared"]) for r in rows), 11038)
            self.assertEqual(sum(int(r["different"]) for r in rows), int(report["different"]))
            gains = [r for r in evidence("gains") if r["program"] == report["program"]]
            self.assertEqual(len(gains), int(report["gain_differences"]))
            self.assertEqual(
                sum(r["delta_dB"] == "null" for r in gains), int(report["null_changes"])
            )
            if report["program"] == "nec2d-bz":
                continue
            self.assertEqual(report["different"], "631")
            self.assertEqual(len(gains), 9)
            self.assertFalse(
                any(
                    int(r["different"])
                    for r in rows
                    if r["kind"] in ("feed", "wire", "charge", "coupling")
                )
            )

    def test_output_and_storage_controls(self):
        wide = evidence("rounding")
        self.assertEqual(len(wide), 9)
        for r in wide:
            narrow = Decimal(r["hosted_dB"])
            guide = Decimal(r["guide_dB"])
            x = Decimal(r["wider_dB"])
            self.assertEqual(x.quantize(Decimal("0.01")), narrow)
            self.assertEqual(abs(guide - narrow), Decimal("0.01"))
            self.assertEqual(abs(x - (guide + narrow) / 2), Decimal(r["midpoint_distance_dB"]))
        changed = evidence("storage")
        self.assertEqual(len(changed), 13)
        for r in changed:
            self.assertEqual((r["example"], r["field"]), ("6", "phi_abs"))
            self.assertEqual(r["dx"], r["in_core"])
            self.assertEqual(Decimal(r["disk"]) - Decimal(r["dx"]), Decimal("1e-16"))
