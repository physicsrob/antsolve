"""Regression semantics, including cases where the reference failed first."""

from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import check, outcomes, qualify, reserve
from compatibility.acceptance.outcomes import COASTAL, DEV6, MOXON, TERMINAL, changes, read


class CompatibilityCheck(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.output = self.root / "run"
        self.output.mkdir()

    def case(self, label, *ids):
        original = read(DEV6 / label / "decision.json")
        decision = dict(models=[m for m in original["models"] if m["id"] in ids])
        self.assertEqual(len(decision["models"]), len(ids))
        selection = read(DEV6 / label / "selection.json")
        (self.output / "selection.json").write_bytes(reserve.encode(selection))
        return decision

    def test_pinned_populations_and_exceptions(self):
        check.verify_rules()
        counts = {}
        for label in check.PUBLIC:
            results = outcomes.pairs(read(DEV6 / label / "decision.json"))
            counts[label] = len(results), {k for k, v in results.items() if not v["passed"]}
        self.assertEqual(
            counts,
            {
                "first": (186, {(MOXON, "free")}),
                "second": (142, {(COASTAL, "fixed"), (COASTAL, "free"), (TERMINAL, "free")}),
                "spot": (10, set()),
            },
        )

    def test_equal_total_still_reports_the_new_loss_and_the_gain(self):
        other = "fresh-568286dfc3d14e1a"
        before = self.case("second", other, TERMINAL)
        after = deepcopy(before)
        by_id = {m["id"]: m["results"] for m in after["models"]}
        by_id[TERMINAL]["free"], by_id[other]["free"] = (
            by_id[other]["free"],
            by_id[TERMINAL]["free"],
        )
        for d in (before, after):
            self.assertEqual(qualify.summarize(d["models"])["passed"], 1)
        result = changes(before, after, self.output, self.root)
        self.assertEqual(result["improvements"], [TERMINAL + "/free"])
        self.assertEqual(result["regressions"], [other + "/free terminal_impedance_ohm"])

    def test_terminal_exception_has_one_location_and_bounded_error(self):
        before = self.case("second", TERMINAL)
        same = changes(before, before, self.output, self.root)
        self.assertEqual(len(same["exceptions"]), 1)
        for wrong in (dict(error=1e12), dict(location="another port"), dict(violations=2)):
            after = deepcopy(before)
            row = after["models"][0]["results"]["free"]
            row["discrepancies"]["terminal_impedance_ohm"].update(wrong)
            with self.subTest(wrong=wrong):
                self.assertTrue(changes(before, after, self.output, self.root)["regressions"])
        for broken in (dict(layout=False), dict(effects=False), dict(discrepancies={})):
            after = deepcopy(before)
            after["models"][0]["results"]["free"].update(broken)
            with self.subTest(broken=broken):
                self.assertTrue(changes(before, after, self.output, self.root)["regressions"])

    def test_incomplete_or_duplicate_profile_coverage_is_an_error(self):
        before = self.case("second", COASTAL)
        after = deepcopy(before)
        del after["models"][0]["results"]["fixed"]
        with self.assertRaisesRegex(ValueError, "set changed"):
            changes(before, after, self.output, self.root)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            outcomes.pairs(dict(models=after["models"] * 2))

    def test_reference_failure_cannot_mask_candidate_failure(self):
        for label, name, count in (("first", MOXON, 1), ("second", COASTAL, 2)):
            before = self.case(label, name)
            with (
                self.subTest(label=label),
                patch.object(outcomes, "coastal_reference", return_value=b""),
            ):
                result = changes(before, before, self.output, self.root)
                self.assertEqual(len(result["regressions"]), count)
                self.assertFalse(result["exceptions"])

    def test_singular_line_requires_the_specific_rejection_without_side_effects(self):
        before = self.case("first", MOXON)
        folder = self.output / "captures" / MOXON / "free" / "candidate"
        (folder / "effects").mkdir(parents=True)
        (folder / "input.nec").write_bytes(b"test")
        (folder / "status").write_bytes(b"1\n")
        (folder / "stderr").write_bytes(
            b"nec-neo: line 20 (RP): Half-wave transmission line requires a voltage constraint\n"
        )
        record = dict(id=MOXON, free=dict(input_sha256=qualify._digest(b"test")))
        (self.output / "selection.json").write_bytes(reserve.encode(dict(models=[record])))
        self.assertFalse(changes(before, before, self.output, self.root)["regressions"])
        for file in ("stderr", "status", "input.nec", "listing.out", "effects/plot"):
            path = folder / file
            saved = path.read_bytes() if path.exists() else None
            path.write_bytes(b"unexpected")
            with self.subTest(file=file):
                self.assertTrue(changes(before, before, self.output, self.root)["regressions"])
            if saved is None:
                path.unlink()
            else:
                path.write_bytes(saved)

    def test_missing_cache_does_not_fall_back_to_partial_scores(self):
        with patch.object(check, "build_wheel") as build, redirect_stderr(StringIO()) as err:
            self.assertEqual(check.main(["--cache", str(self.root)]), 2)
        build.assert_not_called()
        self.assertIn("COMPAT_CACHE", err.getvalue())

    def test_rule_drift_is_detected(self):
        original = check.capture._digest
        for name in ("check.sha256", "baseline.sha256", "compare.py", "test_backend_replay.py"):
            with (
                self.subTest(file=name),
                patch.object(
                    check.capture,
                    "_digest",
                    side_effect=lambda p: "altered" if p.name == name else original(p),
                ),
                self.assertRaises(ValueError),
            ):
                check.verify_rules()

    def test_changed_wheel_between_suites_is_not_a_valid_run(self):
        with (
            patch.object(
                check.regression,
                "replay",
                return_value=dict(run=dict(builds=dict(candidate="different"))),
            ),
            redirect_stdout(StringIO()),
            self.assertRaisesRegex(ValueError, "candidate changed"),
        ):
            check.public("spot", self.root, self.output, self.root / "new.whl", 1, "expected")
