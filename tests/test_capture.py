"""Single-attempt capture protocol on three tiny, source-reviewed controls."""

from contextlib import redirect_stderr, redirect_stdout
import io
import json
import os
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import capture, qualify, regression, reserve
from compatibility.acceptance.mode import launcher
from compatibility.models.corpus import records
from tests.test_reserve import plan_for

SOIL = b"""CE Elevated wire over soil
GW 3 11 -7 0 4 7 0 4 .002
GE 1
GN 2 0 0 0 13 .005
FR 0 1 0 0 10
EX 0 3 6 0 1
XQ
EN
"""

DISK = b"""CE Disk matrix and a short sweep
GW 1 71 0 0 -.24 0 0 .24 .0001
GE
FR 0 2 0 0 290 5
EX 0 1 36 0 1
RP 0 5 1 1000 0 0 45 0
EN
"""


def control_plan():
    plan = plan_for()
    for key, data in (("soil", SOIL), ("disk", DISK)):
        reserve.register_model(plan, key, key, "synthetic", records(data), {})
    if len(plan.decks) != 6 or len(plan.ground) != 2:
        raise ValueError("unexpected control preflight")
    return plan


class Capture(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name) / ".build"
        self.stage = self.folder / "stage"
        self.builds = {"fixed": "a" * 64, "free": "b" * 64}
        self.wheel = "c" * 64
        self.plan = control_plan()
        self.lock = self.plan.digest()
        self.digest = reserve.stage(
            self.plan, self.stage, self.builds, self.wheel, expected=self.lock
        )

    def test_review_lock_required_even_with_matching_registration(self):
        with self.assertRaisesRegex(ValueError, "reviewed selection"):
            capture._stage(self.stage, self.digest)
        with patch.object(reserve, "PLAN_SHA256", self.lock):
            doc, plan = capture._stage(self.stage, self.digest)
            self.assertEqual(plan.decks, self.plan.decks)
            with self.assertRaisesRegex(ValueError, "registration"):
                capture._stage(self.stage, "f" * 64)
            file = self.stage / "inputs" / doc["models"][0]["id"] / "free" / "input.nec"
            file.write_bytes(file.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "screened digest"):
                capture._stage(self.stage, self.digest)

    def test_unexpected_files_retained_and_incomplete_launch_does_not_retry(self):
        data = self.plan.decks["soil", "fixed"]
        raw = self.folder / "raw"
        pair = self.folder / "pair"

        def program(work, args, stdin):
            self.assertEqual(stdin, data)
            self.assertEqual((work / "case.nec").read_bytes(), data)
            for name, blob in (
                ("status", b"1\n"),
                ("stderr", b"failure\n"),
                ("stdout", b""),
                ("fort.11", b"a"),
                ("fort.8", b"b"),
                ("other", b"c"),
            ):
                (work / name).write_bytes(blob)
            return "1"

        with patch.object(capture, "_invoke", side_effect=program) as spawn:
            self.assertEqual(
                capture._side(pair, raw, "reference", data, "fixed", self.folder, None, None), "1"
            )
            with self.assertRaises(FileExistsError):
                capture._side(pair, raw, "reference", data, "fixed", self.folder, None, None)
            spawn.assert_called_once()
        out = pair / "reference"
        self.assertEqual((out / "stderr").read_bytes(), b"failure\n")
        self.assertEqual({p.name for p in (out / "effects").iterdir()}, {"other", "fort.8"})
        self.assertTrue((raw / "reference" / "fort.11").exists())

    def test_missing_native_table_retains_candidate_attempt(self):
        archive = self.folder / "failed-table"
        with (
            patch.object(capture, "_side", return_value="0") as spawn,
            patch.object(capture, "_ground", side_effect=ValueError("bad native grid")),
            redirect_stdout(io.StringIO()),
        ):
            capture.capture(self.plan, archive, None, None)
        for profile in ("fixed", "free"):
            folder = archive / "captures" / "soil" / profile
            self.assertEqual(
                (folder / "reference" / "capture-error").read_text(), "bad native grid"
            )
            self.assertEqual(
                [call.args[2] for call in spawn.call_args_list if call.args[0] == folder],
                ["candidate"],
            )

    def test_resume_skips_both_sides_of_interrupted_pairs(self):
        archive = self.folder / "partial"
        with patch.object(capture, "_side", side_effect=KeyboardInterrupt) as spawn:
            with self.assertRaises(KeyboardInterrupt):
                capture.capture(self.plan, archive, None, None)
        spawn.assert_called_once()
        first = spawn.call_args.args[1]
        self.assertTrue(first.is_dir())
        with (
            patch.object(capture, "_side", return_value="0") as spawn,
            patch.object(capture, "_ground"),
            redirect_stdout(io.StringIO()),
        ):
            capture.capture(self.plan, archive, None, None, resume=True)
        self.assertEqual(len(spawn.call_args_list), 2 * (len(self.plan.decks) - 1))
        self.assertNotIn(first, {call.args[1] for call in spawn.call_args_list})

    def test_replay_rejects_changed_reference_files_before_launch(self):
        archive = self.folder / "source"
        archive.mkdir()
        doc = json.loads((self.stage / "selection.json").read_bytes())
        run = dict(id="test", builds=doc["builds"], selection_sha256=self.digest)
        (archive / "run.json").write_bytes(reserve.encode(run))
        for (model, profile), deck in self.plan.decks.items():
            folder = archive / "captures" / model / profile / "reference"
            (folder / "effects").mkdir(parents=True)
            (folder / "input.nec").write_bytes(deck)
        base = self.stage, self.digest, archive
        wheel = self.folder / "test.whl"
        wheel.write_bytes(b"a new wheel")
        with (
            patch.object(reserve, "PLAN_SHA256", self.lock),
            patch.object(capture, "_invoke") as launch,
        ):
            references = regression.index(*base)
            for file in ("input.nec", "status", "listing.out", "stderr", "effects/plot"):
                path = folder / file
                before = path.read_bytes() if path.exists() else None
                path.write_bytes(b"altered")
                with (
                    self.subTest(member=file),
                    self.assertRaisesRegex(ValueError, "reference index"),
                ):
                    regression.replay(*base, references, wheel, self.folder / "changed")
                if before is None:
                    path.unlink()
                else:
                    path.write_bytes(before)
            (folder / "status").symlink_to(wheel)
            with self.assertRaisesRegex(ValueError, "unexpected reference member"):
                regression.index(*base)
            launch.assert_not_called()

    @unittest.skipUnless(
        os.getenv("ANTSOLVE_WHEEL") and os.getenv("ANTSOLVE_NATIVE"),
        "needs the wheel and pinned native builds",
    )
    def test_full_rehearsal(self):
        build = Path(os.environ["ANTSOLVE_NATIVE"])
        wheel = Path(os.environ["ANTSOLVE_WHEEL"])
        target = self.folder / "actual"
        digest = reserve.stage(
            self.plan,
            target,
            reserve.build_hashes(build),
            capture._digest(wheel),
            expected=self.lock,
        )
        archive = self.folder / "run"
        args = (target, digest, build, wheel, archive, "rehearsal")
        with (
            patch.object(reserve, "PLAN_SHA256", self.lock),
            patch.object(capture, "_RUN", launcher(capture._RUN)),
            redirect_stdout(io.StringIO()),
        ):
            capture.run(*args)
            with self.assertRaises(FileExistsError):
                capture.run(*args)
            with self.assertRaisesRegex(ValueError, "resume"):
                capture.run(*args[:-1], "other", resume=True)
            capture.run(*args, resume=True)
        result = qualify.score((target / "selection.json").read_bytes(), digest, archive)
        issues = [
            (item["id"], p, decision.get("note"))
            for item in result["models"]
            for p, decision in item["results"].items()
            if not decision["passed"]
        ]
        logs = [json.loads(row) for row in (archive / "runtime.jsonl").read_text().splitlines()]
        self.assertEqual(len(logs), 12, logs)
        for profile, name in (("fixed", "fort.21"), ("free", "SOM2D.NEC")):
            raw = archive / "raw" / "soil" / profile
            self.assertTrue((raw / "reference" / name).exists())
            self.assertFalse((raw / "candidate" / name).exists())
        self.assertEqual(issues, [], logs)
        self.assertEqual(result["summary"]["passed"], 3)

        # Exercise the replay bookkeeping without a second simulation. Only
        # the already captured candidate side is substituted for a fresh run.
        def same_candidate(pair, raw, side, deck, profile, build, installed, table):
            self.assertEqual(side, "candidate")
            self.assertIsNone(build)
            self.assertIsNone(table)
            source = archive / "captures" / pair.parent.name / profile / side
            self.assertEqual(deck, (source / "input.nec").read_bytes())
            shutil.copytree(source, pair / side)
            return "0"

        with (
            patch.object(reserve, "PLAN_SHA256", self.lock),
            patch.object(capture, "_side", side_effect=same_candidate) as runner,
            redirect_stderr(io.StringIO()),
        ):
            index = regression.index(target, digest, archive)
            output = self.folder / "replay"
            rerun = regression.replay(target, digest, archive, index, wheel, output, 2)
            self.assertEqual(rerun["models"], result["models"])
            self.assertTrue(rerun["run"]["id"].startswith("regression-"))
            with self.assertRaises(FileExistsError):
                regression.replay(target, digest, archive, index, wheel, output)
            self.assertEqual(runner.call_count, 6)
            self.assertEqual(index, regression.index(target, digest, archive))
