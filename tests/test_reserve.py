"""Registration exercises with synthetic records and optional private verification."""

import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility.acceptance import qualify, reserve
from compatibility.models.corpus import records, sha

SOURCES = os.environ.get("ANTSOLVE_RESERVE_SOURCES")
BUILDS = {"fixed": "a" * 64, "free": "b" * 64}
WHEEL = "c" * 64
TEST = b"""CE Private title
GW 5 9 0 0 .23 0 0 .78 .0016
GE
EX 0 5 5 0 1
FR 0 1 0 0 180
RP 0 3 1 1000 0 0 30
EN
"""


def plan_for(data=TEST):
    plan = reserve.Plan([], [], [], {})
    reserve.register_model(plan, "test-01", "test-family", "synthetic", records(data), {})
    return plan


class Selection(unittest.TestCase):
    def test_physical_key_groups_sampling_variants(self):
        expected = reserve.physical_key(records(TEST))
        for data in (
            TEST.replace(b"180", b"220"),
            TEST.replace(b"RP 0 3", b"RP 0 5"),
            TEST.replace(b"RP ", b"NE 0 2 1 1 .2 .2 .2 .1\nRP "),
        ):
            self.assertEqual(reserve.physical_key(records(data)), expected)
        changed = TEST.replace(b"RP 0", b"RP 3")
        self.assertNotEqual(reserve.physical_key(records(changed)), expected)

    def test_all_exclusion_reasons_remain_in_audit(self):
        data = TEST.replace(b"GW 5 9 0 0 .23 0 0 .78 .0016", b"GH 5 302 .2 3 .04 0 .04 0 .001")
        plan = plan_for(data)
        reasons = plan.audit[0]["fixed"]["exclusions"]
        self.assertTrue(any("GH" in reason for reason in reasons))
        self.assertTrue(any("storage" in reason for reason in reasons))
        self.assertEqual(set(plan.models[0]["fixed"]), {"excluded"})
        self.assertEqual(set(plan.decks), {("test-01", "free")})
        invalid = plan_for(TEST.replace(b"EX 0 5 5", b"EX 0 5 11"))
        self.assertFalse(invalid.audit[0]["selected"])
        self.assertFalse(invalid.decks)
        self.assertFalse(invalid.models)

    def test_build_and_selection_are_independently_bound(self):
        plan = plan_for()
        lock = plan.digest()
        first = reserve.selection(plan, BUILDS, WHEEL)
        second = reserve.selection(plan, BUILDS, "d" * 64)
        self.assertNotEqual(sha(first), sha(second))
        self.assertEqual(qualify.register(first)["models"], qualify.register(second)["models"])
        self.assertEqual(lock, plan.digest())
        with self.assertRaises(ValueError):
            reserve.selection(plan, BUILDS, "not-a-digest")
        plan.decks["test-01", "fixed"] += b"\n"
        with self.assertRaisesRegex(ValueError, "screened digest"):
            plan.digest()

    def test_input_staging_preserves_exact_registered_bytes(self):
        plan = plan_for(TEST.replace(b"EX ", b"GN 2 0 0 0 11 .002\nEX "))
        lock = plan.digest()
        with TemporaryDirectory() as temp:
            output = Path(temp) / ".build" / "qualification"
            captured = reserve.stage(plan, output, BUILDS, WHEEL, expected=lock)
            self.assertEqual(output.stat().st_mode & 0o077, 0)
            data = (output / "selection.json").read_bytes()
            self.assertEqual(sha(data), captured)
            selection = qualify.register(data)
            for profile in ("fixed", "free"):
                path = output / "inputs" / "test-01" / profile / "input.nec"
                self.assertEqual(
                    sha(path.read_bytes()), selection["models"][0][profile]["input_sha256"]
                )
            audit = json.loads((output / "audit.json").read_bytes())
            ground = json.loads((output / "ground.json").read_bytes())
            self.assertEqual(
                sha(reserve.encode(dict(models=selection["models"], audit=audit, ground=ground))),
                lock,
            )
            self.assertEqual(
                ground,
                [
                    dict(id="test-01", profile=p, eps="11", sigma="0.002", mhz="180")
                    for p in ("fixed", "free")
                ],
            )
            with self.assertRaises(FileExistsError):
                reserve.stage(plan, output, BUILDS, WHEEL, expected=lock)

    def test_inconsistent_plan_or_reference_is_rejected_before_writing(self):
        plan = plan_for()
        lock = plan.digest()
        with TemporaryDirectory() as temp:
            output = Path(temp) / ".build" / "case"
            wrong = Path(temp) / "printed"
            wrong.mkdir()
            (wrong / "nec").write_bytes(b"unverified")
            with self.assertRaisesRegex(ValueError, "reference executable"):
                reserve.build_hashes(Path(temp))
            plan.audit[0]["selected"] = False
            with self.assertRaisesRegex(ValueError, "independent input lock"):
                reserve.stage(plan, output, BUILDS, WHEEL, expected=lock)
            self.assertFalse(output.exists())

    def test_invalid_and_duplicate_names(self):
        plan = plan_for()
        for key in ("test-01", "../case", "lost/file"):
            with self.assertRaises(ValueError):
                reserve.register_model(plan, key, "family", "test", records(TEST), {})

    @unittest.skipUnless(SOURCES, "requires a private authenticated package cache")
    def test_authenticated_reserve(self):
        plan = reserve.prepare(Path(SOURCES))
        self.assertEqual(plan.digest(), reserve.PLAN_SHA256)
        self.assertEqual(plan.summary()["reviewed"], 75)
        self.assertEqual(plan.summary()["selected"], 71)
        self.assertEqual(plan.summary()["profiles"], {"fixed": 51, "free": 71})
        self.assertEqual(plan.summary()["pairs"], 122)
        self.assertEqual(plan.summary()["families"], 18)
        self.assertTrue(
            all(
                r["selected"] or all(r[p]["exclusions"] for p in qualify.PROFILES)
                for r in plan.audit
            )
        )
        self.assertFalse(plan.ground)
        # No immutable registration with a placeholder wheel is written.
        self.assertEqual(
            len(qualify.register(reserve.selection(plan, BUILDS, WHEEL))["models"]), 71
        )
