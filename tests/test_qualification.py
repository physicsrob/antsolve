"""Exercise prospective qualification using synthetic records only."""

from contextlib import redirect_stdout
from copy import deepcopy
import csv
import hashlib
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility.acceptance import qualify
from compatibility.writer import render


def digest(data):
    return hashlib.sha256(data).hexdigest()


class Registration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.deck = (
            b"CE Synthetic gate fixture\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\nEX 0 1 4 0 1\nXQ\nEN\n"
        )
        cls.report = render(cls.deck, "free", "numpy", "nec2d").encode("ascii")
        cls.fixed = render(cls.deck, "free", "numpy", "nec1981").encode("ascii")
        cls.record = {
            "input_sha256": digest(cls.deck),
            "serialization": "test only",
            "effects": [],
        }

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.archive = Path(temp.name)
        self.manifest = self.archive / "selection.json"
        self.model = {
            "id": "toy-01",
            "source": "synthetic",
            "family": "dipole",
            "features": ["free-space", "voltage"],
            "fixed": {"excluded": "synthetic free syntax only"},
            "free": deepcopy(self.record),
        }
        self.doc = {
            "builds": {n: digest(n.encode()) for n in ("candidate", "fixed", "free")},
            "criteria_sha256": digest((qualify.HERE / "criteria.md").read_bytes()),
            "models": [self.model],
        }
        self.pair = self.archive / "captures" / self.model["id"] / "free"
        self.write_pair(self.pair)
        self.freeze()

    def write_pair(self, pair):
        for side in ("candidate", "reference"):
            root = pair / side
            root.mkdir(parents=True)
            for name, content in (
                ("input.nec", self.deck),
                ("listing.out", self.report),
                ("status", b"0\n"),
                ("stderr", b""),
            ):
                (root / name).write_bytes(content)

    def freeze(self):
        self.data = json.dumps(self.doc).encode()
        self.manifest.write_bytes(self.data)
        self.sha = digest(self.data)
        self.run = {"id": "toy", "selection_sha256": self.sha, "builds": self.doc["builds"]}
        (self.archive / "run.json").write_text(json.dumps(self.run))

    def score(self):
        return qualify.score(self.data, self.sha, self.archive)

    def test_register_and_score_from_frozen_bytes(self):
        capture = StringIO()
        with redirect_stdout(capture):
            self.assertEqual(qualify.main([str(self.manifest)]), 0)
        self.assertEqual(
            json.loads(capture.getvalue()), {"selection_sha256": self.sha, "models": 1}
        )
        args = [str(self.manifest), "--archive", str(self.archive), "--digest", self.sha]
        with redirect_stdout(StringIO()):
            self.assertEqual(qualify.main(args), 0)
        self.assertEqual(self.score()["summary"]["profile"], {"free": {"passed": 1, "models": 1}})
        (self.pair / "candidate" / "listing.out").unlink()
        with redirect_stdout(StringIO()):
            self.assertEqual(qualify.main(args), 1)

    def test_freeze_rejects_edits_duplicate_serializations_and_development_inputs(self):
        with self.assertRaisesRegex(ValueError, "frozen"):
            qualify.score(self.data + b" ", self.sha, self.archive)
        with self.assertRaisesRegex(ValueError, "duplicate JSON"):
            qualify.register(b'{"models":[],"models":[]}')
        with (qualify.HERE / "evidence" / "smoke" / "scorecard.tsv").open() as f:
            old = next(csv.DictReader(f, delimiter="\t"))["input_sha256"]
        for changes, problem in (
            ({"id": "../escape"}, "invalid"),
            ({"free": {"excluded": "capacity"}}, "no applicable"),
            ({"fixed": {"excluded": " "}}, "invalid"),
            ({"free": dict(self.record, input_sha256=old)}, "development deck"),
            ({"features": ["dup", "dup"]}, "distinct"),
        ):
            models = [dict(self.model, **changes)]
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, problem):
                qualify.register(json.dumps(dict(self.doc, models=models)))
        for ident in ("toy-01", "other"):
            with self.subTest(ident=ident), self.assertRaisesRegex(ValueError, "duplicate"):
                qualify.register(
                    json.dumps(dict(self.doc, models=[self.model, dict(self.model, id=ident)]))
                )

    def test_one_vote_requires_same_profiles_and_all_layers(self):
        self.model["fixed"] = deepcopy(self.record)
        self.freeze()
        status = self.score()["summary"]
        self.assertEqual((status["models"], status["passed"]), (1, 0))
        self.assertEqual(status["profile"]["free"]["passed"], 1)
        self.assertEqual(status["profile"]["fixed"]["passed"], 0)
        self.assertEqual(status["feature"]["voltage"]["passed"], 0)
        fixed = self.pair.parent / "fixed"
        self.write_pair(fixed)
        self.assertEqual(self.score()["summary"]["passed"], 0)
        for side in ("candidate", "reference"):
            (fixed / side / "listing.out").write_bytes(self.fixed)
        self.assertEqual(self.score()["summary"]["passed"], 1)
        listing = self.pair / "candidate" / "listing.out"
        listing.write_bytes(self.report.replace(b"POWER BUDGET", b"POWER BADGET"))
        self.assertEqual(self.score()["summary"]["passed"], 0)
        listing.write_bytes(self.report)
        (self.pair / "candidate" / "status").write_bytes(b"3\n")
        self.assertFalse(self.score()["summary"]["meets_99_percent"])

    def test_wrong_inputs_failed_captures_and_absent_artifacts_cannot_pass(self):
        for side in ("reference", "candidate"):
            for name in ("input.nec", "listing.out", "stderr", "status"):
                record = self.pair / side / name
                before = record.read_bytes()
                record.write_bytes(b"bad")
                with self.subTest(side=side, name=name):
                    self.assertEqual(self.score()["summary"]["passed"], 0)
                record.write_bytes(before)
        self.model["free"]["effects"] = ["result.dat"]
        self.freeze()
        self.assertEqual(self.score()["summary"]["passed"], 0)
        for side in ("reference", "candidate"):
            folder = self.pair / side / "effects"
            folder.mkdir()
            (folder / "result.dat").write_bytes(b"ok")
        self.assertEqual(self.score()["summary"]["passed"], 1)
        (folder / "result.dat").write_bytes(b"different")
        self.assertEqual(self.score()["summary"]["passed"], 0)
        (folder / "result.dat").write_bytes(b"ok")
        (folder / "extra").write_bytes(b"")
        self.assertFalse(self.score()["summary"]["meets_99_percent"])

    def test_unregistered_side_files_and_second_attempts_cannot_pass(self):
        for item in ("candidate/fort.21", "reference/other.out", "attempt2"):
            path = self.pair / item
            path.write_bytes(b"")
            self.assertEqual(self.score()["summary"]["passed"], 0)
            path.unlink()
        self.assertEqual(self.score()["summary"]["passed"], 1)

    def test_unregistered_results_or_wrong_build_are_rejected(self):
        self.run["builds"]["candidate"] = digest(b"new")
        (self.archive / "run.json").write_text(json.dumps(self.run))
        with self.assertRaisesRegex(ValueError, "builds"):
            self.score()
        self.freeze()
        (self.pair.parent / "fixed").mkdir()
        with self.assertRaisesRegex(ValueError, "unregistered profile"):
            self.score()

    def test_target_uses_integer_model_counts_and_never_rounded_percentages(self):
        for count, fails, passed in (
            (75, 1, False),
            (99, 1, False),
            (100, 1, True),
            (199, 2, False),
            (200, 2, True),
        ):
            rows = [
                dict(
                    self.model,
                    id=f"toy-{i}",
                    results={"fixed": {"passed": i >= fails}, "free": {"passed": True}},
                )
                for i in range(count)
            ]
            totals = qualify.summarize(rows)
            self.assertEqual(totals["models"], count)
            self.assertEqual(totals["meets_99_percent"], passed)
            self.assertEqual(totals["family"]["dipole"]["passed"], count - fails)
