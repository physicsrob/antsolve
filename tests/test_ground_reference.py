"""Offline checks for the UDel provenance replay. No NumPy, wheel or compiler needed."""

import ast
import csv
from pathlib import Path
import tempfile
import unittest

from compatibility.ground_reference import replay


def numbers(record):
    return tuple(map(float, record.split()))


class GroundReference(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with (replay.HERE / "results.tsv").open() as source:
            cls.rows = list(csv.DictReader(source, delimiter="\t"))

    def test_published_table_matches_independent_transcription(self):
        # Read the existing experiment's literals without importing the solver or its dependencies.
        script = replay.HERE.parents[1] / "experiments/reference/height_sweep.py"
        (checks,) = (
            ast.literal_eval(node.value)
            for node in ast.parse(script.read_text()).body
            if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") == "CHECKS"
        )
        expected = {
            f"hf_{round(h*100):02d}_g{gn}": (f"{h*(299.792458/7.15):.4f}", vals[i : i + 3])
            for h, *vals in checks
            for gn, i in ((0, 0), (2, 3))
        }
        self.assertEqual(len(self.rows), 14)
        self.assertEqual([row["case"] for row in self.rows], list(expected))
        self.assertEqual(len({r["input_sha256"] for r in self.rows}), 14)
        for row in self.rows:
            height, values = expected[row["case"]]
            self.assertEqual(row["height_m"], height)
            self.assertEqual(row["page"], replay.display(values))
            for source in ("november", "wheel"):
                self.assertEqual(replay.display(numbers(row[source])), row["page"])

    def test_same_inputs_separate_implementations(self):
        disputed = [
            r["case"] for r in self.rows if replay.display(numbers(r["nec2dx"])) != r["page"]
        ]
        self.assertEqual(disputed, ["hf_02_g2", "hf_05_g2", "hf_50_g2"])
        low = self.rows[1]
        self.assertGreater(numbers(low["nec2dx"])[1], 9)
        self.assertLess(numbers(low["november"])[1], -9)

    def test_grid_control_and_scalar_branch_counts(self):
        with (replay.HERE.parent / "fortran/results.tsv").open() as source:
            grids = [
                row["grid_sha256"]
                for row in csv.DictReader(source, delimiter="\t")
                if row["profile"] == "nec81"
                and row["group"] == "heights"
                and row["case"].endswith("g2")
            ]
        self.assertEqual(grids, [replay.GRID_SHA] * 7)
        counts = []
        for row in self.rows:
            self.assertEqual(int(row["used_first_grid"]), 0)
            if row["case"].endswith("g0"):
                self.assertEqual(row["wheel_sun4"], "-")
                self.assertEqual(row["intrp"], row["gwave"])
                self.assertEqual(int(row["intrp"]), 0)
                continue
            common = numbers(row["wheel_sun4"])
            self.assertEqual(replay.display(common), row["page"])
            self.assertLess(
                abs(complex(*common[:2]) - complex(*numbers(row["wheel"])[:2])), 0.002731
            )
            counts.append(tuple(int(row[k]) for k in ("intrp", "within_0p2", "gwave")))
        self.assertEqual(
            counts,
            [
                (3657, 2953, 0),
                (2007, 1199, 0),
                (2083, 21, 0),
                (2007, 0, 0),
                (1743, 0, 0),
                (1407, 0, 0),
                (0, 0, 441),
            ],
        )

    def test_page_parser_selects_only_nec81(self):
        fields = [
            "0.02&lambda;",
            "1.0 + 2.0j",
            "3.0 &minus; 4.0j",
            "unused",
            "&minus;5.00 dBi",
            "6.00 dBi",
            "unused",
        ]
        html = "<tr>" + "".join(f"<td>{x}</td>" for x in fields) + "</tr>"
        self.assertEqual(
            list(replay.published(html)), [("0.02", 0, (1, 2, -5)), ("0.02", 2, (3, -4, 6))]
        )

    def test_reject_unpinned_sources(self):
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory)
            wheel = cache / replay.WHEEL
            wheel.write_bytes(b"unexpected")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                replay.checked(wheel, replay.WHEEL_SHA)
            with self.assertRaisesRegex(ValueError, "November"):
                replay.verify_archive(cache)
