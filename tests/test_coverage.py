"""The compatibility crosswalk indexes evidence. It never certifies a requirement."""

from contextlib import redirect_stdout
import io
import json
import unittest
from unittest.mock import patch

from compatibility.coverage import index
from compatibility.coverage.__main__ import main


class CoverageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.items, cls.evidence = index.read()
        cls.by_id = {row["requirement"]["id"]: row for row in cls.items}

    def test_distinct_contract_rows_and_links(self):
        self.assertEqual(len(self.by_id), 176)
        for baseline, expected in (
            (True, (142, 142, 73, 129, 71, 53, 70, 419)),
            (False, (34, 31, 21, 28, 16, 5, 21, 97)),
        ):
            items = [r for r in self.items if (r["requirement"]["target"] == "1981") == baseline]
            keys = {k for r in items for refs in r["witnesses"].values() for k in refs}
            s = index.summarize(items)
            actual = (
                s["requirements"],
                *[s["roles"][k] for k in index.ROLES],
                s["all_three"],
                s["scopes"]["paired"],
                s["native_only"],
                len(keys),
            )
            self.assertEqual(actual, expected)
        keys = {k for r in self.items for refs in r["witnesses"].values() for k in refs}
        self.assertEqual(len(keys), 469)
        self.assertEqual(
            {k for k in keys if k.startswith("probe/")},
            {"probe/" + name for name, _, _ in index.programs()},
        )

    def test_overlapping_counts(self):
        baseline = [r for r in self.items if r["requirement"]["target"] == "1981"]
        comparison_only = sum(
            {self.evidence[k]["scope"] for k in r["witnesses"]["negative"]} == {"comparator"}
            for r in baseline
        )
        self.assertEqual(comparison_only, 14)
        self.assertEqual(
            sum("events" in r["scopes"] and "paired" not in r["scopes"] for r in baseline), 7
        )

    def test_no_success_inferred_from_a_link(self):
        self.assertEqual(self.evidence["seq/near_with_kernel"]["scope"], "declined")
        self.assertEqual(self.evidence["seq/restart_KH"]["scope"], "events")
        self.assertEqual(self.evidence["token/blank_real"]["scope"], "parser")
        self.assertEqual(self.evidence["angle/touch_down"]["scope"], "parser")
        self.assertEqual(self.evidence["lex1981/lower_CE"]["scope"], "historical")
        self.assertEqual(set(self.evidence["trace/funet-yagi"]["lines"]), {"nec", "nec-in-core"})
        self.assertEqual(self.evidence["public/guide01-04"]["scope"], "declined")
        self.assertEqual(self.evidence["wire/core/reflector_free"]["scope"], "guard")
        self.assertEqual(self.evidence["limit/sweep41_1"]["scope"], "guard")
        self.assertEqual(self.evidence["direct/core/half"]["scope"], "paired")
        self.assertEqual(self.evidence["direct/nbs/yagi_12"]["scope"], "projected")
        self.assertEqual(self.evidence["direct/public/funet-tonna"]["scope"], "guard")
        self.assertEqual(self.evidence["direct/height/hf_02_g2"]["scope"], "declined")
        self.assertEqual(self.evidence["xnec/4.4.12"]["scope"], "source")
        self.assertEqual(self.evidence["limit/sweep41_0"]["scope"], "native")
        self.assertEqual(self.evidence["ngf/single_gs"]["scope"], "historical")
        self.assertEqual(self.evidence["test/limits/sun4_storage_argument"]["scope"], "unit")
        self.assertEqual(self.evidence["mutation/changed_gain"]["scope"], "comparator")
        self.assertEqual(self.by_id["network.group"]["scopes"], ["historical"])
        self.assertEqual(self.by_id["geometry.move_tags"]["scopes"], ["historical", "native"])
        for item in self.evidence.values():
            if item["scope"] in {"paired", "projected"}:
                self.assertTrue(0 <= item["different_fields"] <= item["printed_fields"])
            else:
                self.assertNotIn("printed_fields", item)
        for row in self.items:
            if row["requirement"]["candidate"] == "absent":
                self.assertNotIn("paired", row["scopes"])

    def test_one_based_lines_and_profiles(self):
        def get(key):
            ref = self.evidence[key]
            data = dict(index.table(index.ROOT / ref["path"]))
            return {label: data[n] for label, n in ref["lines"].items()}

        move = get("move/copy")
        self.assertEqual(
            {k: r["segment"] for k, r in move.items()}, {"nec": "11", "nec2dx-bz": "18"}
        )
        omitted = get("probe/no_en")
        self.assertEqual({r["input_en"] for r in omitted.values()}, {"0"})
        self.assertEqual(
            {k: r["trailer"] for k, r in omitted.items()},
            {"nec2dx": "1", "nec2d": "1", "nec81": "0"},
        )
        self.assertEqual(get("guide/guide05/5-lpda")["result"]["exact"], "1")
        self.assertEqual(get("guide/guide05-positive/5-lpda")["result"]["exact"], "0")
        self.assertEqual({r["outcome"] for r in get("net/stop").values()}, {"ordinal_stop"})
        self.assertEqual(set(get("units/guide10")), {"20", "21"})
        self.assertEqual(len(get("mutation/changed_gain")), 6)
        self.assertEqual(get("paper/pattern")["total_dB"]["different"], "9")
        self.assertEqual(get("surface/udel-patch01")["result"]["NE_rows"], "81")
        self.assertEqual(get("sweep/udel-patch10")["300"]["sweep_core_vs_dx"], "447")
        self.assertEqual(get("ngf/mirror_gr")["nec"]["cell"], "42")
        self.assertEqual(get("join/long-first")["result"]["outcome"], "connection/0")
        self.assertEqual(get("diag/load31")["nec"]["outcome"], "stop")
        self.assertEqual(get("diag/load31")["nec2dx-bz"]["outcome"], "parsed")
        self.assertEqual(get("patch_join/extra")["nec"]["icon"], "10013")
        self.assertEqual(get("impedance/letter")["nec"]["outcome"], "unknown_label")
        self.assertEqual(get("direct/core/loaded")["result"]["layout"], "matched")
        self.assertEqual(get("height/hf_02_g2")["result"]["page"], "72.4 -9.2 -4.24")
        self.assertEqual(get("limit/two_cuts")["nec"]["factor"], "-9.15")
        self.assertEqual({r["outcome"] for r in get("limit/sweep41_1").values()}, {"guarded"})
        self.assertEqual(get("stage/half")["result"]["trial"], "original")
        self.assertEqual(get("cutoff/funet-yagi")["result"]["outer"], "6512")
        half = get("study/core/half")["result"]
        self.assertGreater(int(half["different_fields"]), 0)
        # A later result with every printed number equal is still just one paired case.
        equal = dict(half, different_fields="0", printed_values="equal")
        self.assertEqual(index.report_scope(equal), "paired")
        self.assertEqual(get("study/core/crossed")["result"]["family"], "core")
        self.assertEqual(get("study/network/crossed")["result"]["family"], "network")
        for key, ref in self.evidence.items():
            if ref["scope"] == "unit":
                code = (index.ROOT / ref["path"]).read_text().splitlines()
                for method, n in ref["lines"].items():
                    self.assertIn("def " + method.split(".")[-1] + "(", code[n - 1])

    def test_reject_missing_duplicate_or_misclassified_links(self):
        base = index.ROOT / "compatibility"
        reqs = index.rows(base / "contracts/requirements.tsv")
        links = index.rows(base / "coverage/crosswalk.tsv")
        i = next(i for i, r in enumerate(links) if r["id"] == "geometry.arc")
        change = links[i]
        for bad in (
            links[:-1],
            [*links, links[0]],
            *(
                [*links[:i], dict(change, **values), *links[i + 1 :]]
                for values in (
                    dict(positive="probe/not_a_case"),
                    dict(positive="probe/dipole"),
                    dict(negative="probe/bad_arc probe/arc"),
                    dict(positive="probe/arc mutation/changed_gain"),
                    dict(positive="probe/arc edge/gap"),
                    dict(open_check="-"),
                )
            ),
        ):
            with self.assertRaises(ValueError):
                index.crosswalk(reqs, bad, self.evidence)

    def test_reject_changed_inputs_and_dispositions(self):
        read_table = index.table
        for filename, find, change in (
            ("probes.tsv", {"case": "dipole"}, {"input_sha256": "0" * 64}),
            ("reference.jsonl", {"case": "wave"}, {"input_sha256": "0" * 64}),
            ("patch_join/results.tsv", {"case": "extra"}, {"input_sha256": "0" * 64}),
            ("printed_candidate/results.tsv", {"name": "half"}, {"input_sha256": "0" * 64}),
            ("printed_candidate/results.tsv", {"name": "half"}, {"layout": "missing_storage"}),
            ("ngf/results.tsv", {"case": "single_gs"}, {"input_sha256": "0" * 64}),
            ("limits/results.tsv", {"case": "sweep41_1"}, {"input_sha256": "0" * 64}),
            ("changes/results.tsv", {"case": "copy", "program": "nec"}, {"program": "missing"}),
            (
                "study/comparison.csv",
                {"family": "core", "name": "half"},
                {"identity": "uncompared"},
            ),
            ("challenges.csv", {"mutation": "changed_gain"}, {"observed": "miss"}),
        ):

            def corrupt(path):
                for i, row in read_table(path):
                    if str(path).endswith(filename) and all(
                        row.get(k) == v for k, v in find.items()
                    ):
                        row.update(change)
                    yield i, row

            with self.subTest(filename=filename), patch.object(index, "table", corrupt):
                with self.assertRaises(ValueError):
                    index.catalog()

    def test_case_lookup_with_target_filter(self):
        out = io.StringIO()
        with redirect_stdout(out):
            main(["--case", "probe/no_grid", "--target", "1981"])
        rows = [s.split("\t", 2) for s in out.getvalue().splitlines()]
        self.assertEqual(
            [key for key, _, _ in rows], ["ground.sommerfeld", "file.grid", "failure.catalog"]
        )
        self.assertTrue(all(role == "negative" for _, role, _ in rows))

    def test_json_and_open_work(self):
        out = io.StringIO()
        with redirect_stdout(out):
            main(["--target", "1981", "--missing", "links", "--json"])
        gaps = json.loads(out.getvalue())
        self.assertEqual(gaps["counts"]["1981"]["no_links"], [])
        self.assertEqual(gaps["counts"]["1981"]["requirements"], 0)
        self.assertEqual(gaps["evidence"], {})
        self.assertEqual(gaps["rows"], [])
        self.assertTrue(all(row["open_check"] for row in self.items))
        out = io.StringIO()
        with redirect_stdout(out):
            main(["--show", "network.group", "--json"])
        selected = json.loads(out.getvalue())
        self.assertEqual(len(selected["rows"]), 1)
        self.assertIn("net/wave", selected["evidence"])
        self.assertNotIn("probe/arc", selected["evidence"])


if __name__ == "__main__":
    unittest.main()
