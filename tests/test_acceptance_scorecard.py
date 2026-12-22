"""The comparison denominator follows the frozen inventory, even on failures."""

from collections import Counter
from contextlib import redirect_stdout
import csv
from dataclasses import replace
import io
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from compatibility.acceptance.__main__ import main
from compatibility.acceptance.inventory import Fixture, fixtures
from compatibility.acceptance.scorecard import evaluate, regressions, summary, write
from compatibility.cases import cases
from compatibility.fortran.build import sha
from compatibility.fortran.pilot import listing_hash
from compatibility.writer import render


class Unsupported(ValueError):
    pass


class Inventories(unittest.TestCase):
    def test_no_duplicate_models_profiles_or_smoke_sweeps(self):
        inventory = fixtures()
        self.assertEqual(len(inventory), 300)
        self.assertEqual(len({f.model for f in inventory}), 150)
        self.assertEqual(Counter(f.profile for f in inventory if f.guard), {"fixed": 9, "free": 3})
        by_key = {(f.profile, f.model): f.input_sha256 for f in inventory}
        self.assertEqual(len(by_key), len(inventory))
        public = fixtures("public", "free")
        self.assertEqual(len(public), 39)
        self.assertTrue(all(f.cohort == "public" and f.family for f in public))
        self.assertEqual(len(fixtures(names=["crossed"])), 4)
        self.assertEqual(len(fixtures(names=["network/crossed", "crossed"])), 4)
        with self.assertRaises(ValueError):
            fixtures(names=["missing"])
        smoke = fixtures("smoke")
        self.assertEqual(len(smoke), 24)
        variants = fixtures("variants")
        self.assertEqual(len(variants), 384)
        self.assertEqual({x.cohort for x in variants}, {"variants"})
        self.assertEqual(len({x.family for x in variants}), 12)
        self.assertEqual(set(Counter(x.family for x in variants).values()), {32})
        for f in smoke:
            name = f.model.split("/")[1]
            if name.startswith("fr_"):
                self.assertNotEqual(f.input_sha256, by_key[f.profile, "control/" + name])
            else:
                self.assertEqual(f.input_sha256, by_key[f.profile, "core/" + name])


class Scorecard(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = next(c.data for c in cases("free") if c.name == "xq_xq")
        cls.report = render(cls.data, "free", "numpy", "nec2d")

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.case = Fixture(
            "free", "control/xq_xq", sha(self.data), "case.out", listing_hash(self.report)
        )
        (self.root / "case.nec").write_bytes(self.data)
        (self.root / "case.out").write_text(self.report)
        (self.root / "nec2dx.status").write_text("0\n")
        (self.root / "nec2dx.stderr").write_bytes(b"")
        self.simulate = Mock(return_value=SimpleNamespace(listing=self.report))

    def test_regression_gate_uses_model_identity_and_reference_bytes(self):
        passing = evaluate(self.case, self.root, self.simulate)
        baseline = self.root / "scorecard.tsv"
        write(self.root, [passing])
        self.assertEqual(regressions(baseline, [passing]), [])
        self.assertEqual(regressions(baseline, [replace(passing, candidate_sha256="new")]), [])
        absent = evaluate(
            self.case, self.root, Mock(side_effect=Unsupported("gone")), unsupported=Unsupported
        )
        self.assertIn("unsupported", regressions(baseline, [absent])[0])
        with self.assertRaisesRegex(ValueError, "different baseline"):
            regressions(
                baseline, [replace(passing, case=replace(self.case, input_sha256="changed"))]
            )
        write(self.root, [absent])
        self.assertEqual(regressions(baseline, [passing]), [])

    def test_authenticated_bytes_and_exact_profile(self):
        result = evaluate(self.case, self.root, self.simulate)
        self.simulate.assert_called_once_with(self.data, dialect="free", layout="nec2d")
        self.assertEqual(result.status, "pass")
        self.assertEqual(result.candidate_sha256, self.case.listing_sha256)
        self.simulate.reset_mock()
        for stale in [replace(self.case, input_sha256="0"), replace(self.case, listing_sha256="0")]:
            self.assertEqual(evaluate(stale, self.root, self.simulate).status, "reference_error")
        self.simulate.assert_not_called()

    def test_missing_unsupported_and_unverified_remain_in_denominator(self):
        def score(name, callback=self.simulate, **kw):
            case = replace(self.case, model="control/" + name, **kw)
            return evaluate(case, self.root, callback, unsupported=Unsupported)

        (self.root / "invalid.out").write_text("no tables")
        results = [
            score(
                "unreadable",
                Mock(return_value=SimpleNamespace(listing=self.report)),
                report="invalid.out",
                listing_sha256=listing_hash("no tables"),
            ),
            score("guard", guard="unsafe"),
            score("missing", report="missing.out"),
            score("stale", input_sha256="bogus"),
            score("unsupported", Mock(side_effect=Unsupported("unimplemented"))),
            score("bad", Mock(side_effect=ValueError("bad deck"))),
            score("exception", Mock(side_effect=RuntimeError("unexpected"))),
            score("truncated", Mock(return_value=SimpleNamespace(listing=""))),
            score("ok"),
        ]
        self.simulate.assert_called_once()
        counts = write(self.root / "scores", results)
        overall = next(r for r in counts if r["cohort"] == "all")
        self.assertEqual((overall["models"], overall["passed"]), (9, 1))
        for key in (
            "guarded",
            "missing_reference",
            "reference_error",
            "unsupported",
            "rejected",
            "error",
            "mismatch",
            "unverified",
        ):
            self.assertEqual(overall[key], 1)
        with (self.root / "scores/scorecard.tsv").open() as stream:
            self.assertEqual(len(list(csv.DictReader(stream, delimiter="\t"))), 9)

    def test_joint_requires_same_id_across_profiles(self):
        result = evaluate(self.case, self.root, self.simulate)
        fixed = replace(result, case=replace(self.case, profile="fixed"))
        failed = replace(fixed, status="mismatch", score=replace(fixed.score, numerical=False))

        def joint(rows):
            return next(
                r for r in summary(rows) if r["profile"] == "joint" and r["cohort"] == "all"
            )

        self.assertEqual(joint([result, fixed])["models"], 1)
        self.assertEqual(joint([result, fixed])["passed"], 1)
        self.assertEqual(joint([result, failed])["passed"], 0)
        with self.assertRaises(ValueError):
            list(summary([result, result]))
        with self.assertRaises(ValueError):
            joint([result, replace(fixed, case=replace(fixed.case, model="control/other"))])

    def test_command_can_require_every_case(self):
        output = self.root / "scores"
        args = ["--study", str(self.root), "--output", str(output), "--profile", "free"]
        fake = SimpleNamespace(Unsupported=Unsupported)
        compat = SimpleNamespace(simulate=self.simulate)
        with (
            patch.dict("sys.modules", {"antsolve": fake, "antsolve.compat": compat}),
            redirect_stdout(io.StringIO()),
            patch("compatibility.acceptance.__main__.fixtures", return_value=[self.case]),
        ):
            self.assertEqual(main([*args, "--require-all"]), 0)
            self.simulate.side_effect = Unsupported("blocked")
            self.assertEqual(main(args), 0)
            self.assertEqual(main([*args, "--require-all"]), 1)
            (self.root / "case.out").unlink()
            self.assertEqual(main(args), 1)
