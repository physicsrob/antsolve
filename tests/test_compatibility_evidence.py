"""The observation counts guard a research baseline, not a release threshold."""

from collections import Counter
import csv
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory
import unittest

from compatibility.cases import cases
from compatibility.transport import delimited
from compatibility.fortran.driver import DX, I3, Ground, prepare
from compatibility.lineage.cards import fixed_records, printed
from compatibility.models.corpus import fingerprint, records
from compatibility.program import parse_program
from compatibility.scorecard import ARCHIVE, audit, audit_fixed, index, primary


class FrozenComparisons(unittest.TestCase):
    def test_primary_profiles_do_not_pool_or_substitute_archive(self):
        groups, _ = audit()
        profiles = primary(groups)
        columns = ("inputs", "completed", "guarded", "Unsupported", "layout", "projected", "equal")
        self.assertEqual(
            {k: tuple(row[col] for col in columns) for k, row in profiles.items()},
            {
                "1981 fixed": (150, 141, 9, 35, 95, 11, 0),
                "NEC2DX free": (150, 147, 3, 40, 107, 0, 0),
            },
        )
        with TemporaryDirectory() as directory:
            root = Path(directory)
            self.assertEqual(set(primary(groups, root)), {"NEC2DX free"})
            copytree(ARCHIVE.parent / "printed_candidate", root / "printed-candidate")
            self.assertEqual(primary(groups, root), profiles)

    def test_fixed_status_cannot_hide_unpaired_or_partial_layout(self):
        data = (ARCHIVE.parent / "printed_candidate/results.tsv").read_text("ascii")
        with TemporaryDirectory() as directory:
            path = Path(directory) / "results.tsv"
            for changed in (
                data.replace("missing_storage", "matched", 1),
                data.replace("guarded\tnot_run", "completed\tUnsupported", 1),
                data.replace("core\tbend\t", "core\tbend\t0", 1),
                data + data.splitlines()[1] + "\n",
                data.rsplit("\n", 2)[0] + "\n",
            ):
                self.assertNotEqual(changed, data)
                path.write_text(changed, encoding="ascii")
                with self.assertRaises(ValueError):
                    audit_fixed(path)

    def test_optional_solver_dispatch_evidence(self):
        canonical = {}
        for suite in ("study", "public"):
            for (profile, family, name), item in index(ARCHIVE / suite / "comparison.csv").items():
                if (
                    profile == "nec2dx"
                    and item["identity"] == "matched"
                    and (suite == "study" or family == "dx")
                ):
                    canonical[family, name] = item
        data = index(ARCHIVE.parent / "dispatch.csv", ("family", "name", "backend"))
        self.assertEqual(len(canonical), 107)
        self.assertEqual(len(data), 214)
        for backend, invoked, identical, changes in (
            ("torch-op", 97, 90, 3105),
            ("numpy", 0, 70, 5566),
        ):
            counts = Counter()
            for key, item in canonical.items():
                row = data[key + (backend,)]
                self.assertEqual(row["input_sha256"], item["input_sha256"])
                self.assertEqual(row["torch_sha256"], item["candidate_untimed_sha256"])
                self.assertEqual(row["setups"], item["setups"])
                self.assertEqual(row["printed_fields"], item["printed_fields"])
                self.assertEqual(float(row["max_port_ohm"]), 0.0)
                fields = {
                    k: int(n)
                    for k, n in (tok.split("=") for tok in row["differences_by_column"].split())
                }
                self.assertNotIn("RP.total", fields)
                self.assertEqual(sum(fields.values()), int(row["different_fields"]))
                counts.update(
                    setups=int(row["setups"]),
                    invoked=int(row["operator_calls"]),
                    identical=int(not fields),
                    changes=sum(fields.values()),
                )
            self.assertEqual(
                counts, dict(setups=136, invoked=invoked, identical=identical, changes=changes)
            )

    def test_full_denominators_and_independent_readers(self):
        groups, readers = audit()
        expected = {
            ("study", "nec2dx", "-"): (111, 108, 91),
            ("study", "nec2d", "-"): (111, 96, 81),
            ("study", "nec81", "-"): (111, 102, 91),
            ("public", "nec2dx", "dx"): (39, 39, 16),
            ("public", "nec2d", "free"): (39, 39, 16),
            ("public", "nec81", "sun4"): (39, 34, 16),
            ("public", "nec2dx", "dx-raw"): (26, 26, 11),
            ("public", "nec2d", "original"): (26, 26, 11),
            ("columns", "nec2dx-i3", "-"): (111, 111, 93),
            ("transport", "nec2dx", "-"): (3, 1, 1),
            ("transport", "nec2d", "-"): (13, 11, 10),
        }
        self.assertEqual(set(groups), set(expected))
        for label, counts in groups.items():
            self.assertEqual(
                tuple(counts[k] for k in ("inputs", "completed", "layout")), expected[label]
            )
            self.assertEqual(counts["equal"], 0)
            self.assertGreater(counts["fields"], counts["differences"])
        self.assertEqual(
            readers,
            {
                "lsl_impedance_recovered": 333,
                "lsl_pattern_recovered": 306,
                "lsl_pattern_first_pattern_at_different_frequency": 6,
                "lsl_pattern_no_pattern": 21,
                "plot_recovered": 259,
                "plot_reader_error:ValueError": 4,
                "plot_reader_error:AssertionError": 70,
            },
        )

    def test_cannot_hide_an_unpaired_record_or_claim_value_equality(self):
        with TemporaryDirectory() as tmp:
            archive = copytree(ARCHIVE, Path(tmp) / "data")
            path = archive / "study/comparison.csv"
            original = path.read_text()
            lines = original.splitlines(keepends=True)
            for changed in (
                "".join(r for r in lines if ",guarded," not in r),
                original + lines[1],
                original.replace(",different,", ",equal,", 1),
                original.replace(
                    ",completed,completed,matched,", ",completed,completed,uncompared,", 1
                ),
            ):
                self.assertNotEqual(original, changed)
                path.write_text(changed)
                with self.assertRaises(ValueError):
                    audit(archive)

    def test_original_free_replays_and_numeric_reconstructions(self):
        rows = index(ARCHIVE / "public/comparison.csv")
        for raw, standard in (("dx-raw", "dx"), ("original", "free")):
            checked = 0
            for (profile, family, name), row in rows.items():
                if family != raw:
                    continue
                alt = rows[profile, standard, name]
                self.assertEqual(alt["records_sha256"], row["records_sha256"])
                self.assertEqual(alt["candidate"], row["candidate"])
                self.assertEqual(alt["reference_trace"], row["reference_trace"])
                self.assertEqual(alt["different_fields"], row["different_fields"])
                checked += 1
            self.assertEqual(checked, 26)

    def test_guide_and_diagnostic_anchors(self):
        with (ARCHIVE / "study/guide.csv").open() as f:
            rows = list(csv.DictReader(f))
        for profile in ("nec2dx", "nec2d"):
            subset = [r for r in rows if r["profile"] == profile]
            self.assertEqual(max(float(r["reference_rel"]) for r in subset), 0.0)
            self.assertAlmostEqual(max(float(r["candidate_rel"]) for r in subset), 0.0002029817)
        public = index(ARCHIVE / "public/comparison.csv")
        yagi = public["nec2dx", "dx", "funet-yagi"]
        self.assertAlmostEqual(float(yagi["range_phase_deg"]), 38.44)
        self.assertGreater(float(yagi["RP_field_rel"]), 0.66)
        self.assertLess(float(yagi["RP_without_range_rel"]), 0.008)


class FixedColumns(unittest.TestCase):
    def test_exact_delimited_control(self):
        counts = Counter()
        cols = index(ARCHIVE / "columns/comparison.csv")
        for fixed in cases("fixed"):
            row = cols[I3.solver, fixed.family, fixed.name]
            recoded = delimited(fixed.data)
            self.assertEqual(fingerprint(fixed_records(fixed.data)), fingerprint(records(recoded)))
            if row["reference"] == "completed":
                actual, ground = prepare(fixed.data, I3, native_capacity=True)
                self.assertEqual(fixed.data, actual)
                if ground:
                    self.assertIsInstance(ground, Ground)
                    self.assertEqual(ground.stdin(I3), ground.stdin(DX))
            if row["respelled_free"] == "completed":
                self.assertEqual(row["respelled_free_body_equal"], "True")
                self.assertEqual(float(row["respelled_free_port_ohm"]), 0)
            counts[row["respelled_free"]] += 1
            if row["original_free"] == "completed":
                self.assertEqual(row["same_numbers"], row["original_free_body_equal"])
                counts[row["same_numbers"]] += 1
        self.assertEqual(counts, {"completed": 105, "guarded": 6, "True": 77, "False": 31})

    def test_isolated_first_published_job(self):
        deck = printed("guide01-04").partition(b"NX\n")[0] + b"EN\n"
        expected = next(x for x in cases("fixed") if x.name == "example1")
        for dialect in ("fixed", "fixed-bz"):
            a = parse_program(deck, dialect)
            b = parse_program(expected.data, dialect)
            self.assertEqual(a.source, deck)
            self.assertEqual([x.model for x in a.executions], [x.model for x in b.executions])
            self.assertEqual([x.requests for x in a.executions], [x.requests for x in b.executions])


if __name__ == "__main__":
    unittest.main()
