"""Synthetic, offline tests of the independent second selection."""

import hashlib
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import catalog, fresh, reserve
from compatibility.models import corpus

CONTROL = b"""CM A fabricated example \xb0
CE synthetic
GW 5 7 .1 .2 .3 .2 .4 .71 .0012
GE
EX 0 5 4 0 1
FR 0 3 0 0 120 .5
XQ
EN
"""
NOTICE = b"Fabricated copyright notice\n"


def _object(name, data, **other):
    return dict(
        path=name,
        bytes=len(data),
        sha256=corpus.sha(data),
        blob=hashlib.sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest(),
        **other,
    )


def _index():
    return dict(
        format=2,
        prior_plan=catalog.COMBINED_SHA256,
        sources=[
            dict(
                project="example/fixture",
                commit="1" * 40,
                credit="Synthetic author",
                license="test-only",
                inventory=r"\.nec$",
                notices=[_object("NOTICE", NOTICE)],
                members=[
                    _object(
                        "inputs/test case.nec",
                        CONTROL,
                        family="controls",
                        design="unit-test",
                        review="Fabricated control",
                    ),
                    dict(path="skip.nec", blob="3" * 40, bytes=24, omit="Repeated controls"),
                ],
            )
        ],
    )


class FreshTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name) / ".build"
        root.mkdir()
        self.cache = root / "private"
        self.index = root / "index.json"
        raw = reserve.encode(_index())
        self.index.write_bytes(raw)
        lock = patch.object(fresh, "INDEX_SHA256", corpus.sha(raw))
        lock.start()
        self.addCleanup(lock.stop)

    def load(self):
        with patch.object(fresh, "urlopen", side_effect=[BytesIO(NOTICE), BytesIO(CONTROL)]) as get:
            fresh.fetch(self.index, self.cache)
        self.assertEqual(get.call_count, 2)
        self.assertIn("1" * 40 + "/inputs/test%20case.nec", get.call_args.args[0])

    def test_preserve_program_and_detect_lock_drift(self):
        self.load()
        reviewed = fresh._review(self.cache, _index(), set())
        self.assertEqual(reviewed.summary()["pairs"], 2)
        with (
            patch.object(fresh, "_history", return_value=set()),
            patch.object(fresh, "PLAN_SHA256", reviewed.digest()),
        ):
            plan = fresh.prepare(self.cache, None, None)
            free = plan.decks[plan.models[0]["id"], "free"]
            self.assertEqual(
                corpus.fingerprint(corpus.records(free)),
                corpus.fingerprint(fresh._records(CONTROL)),
            )
            self.assertEqual(plan.audit[0]["free"]["sizes"]["frequency_visits"], 3)
            with (
                patch.object(fresh, "PLAN_SHA256", "2" * 64),
                self.assertRaisesRegex(ValueError, "selection changed"),
            ):
                fresh.prepare(self.cache, None, None)
            with self.assertRaises(FileExistsError):
                fresh.fetch(self.index, self.cache)

    def test_registration_uses_common_staging_contract(self):
        self.load()
        plan = fresh._review(self.cache, _index(), set())
        stage = self.cache.parent / "stage"
        builds = {"fixed": "1" * 64, "free": "2" * 64}
        digest = reserve.stage(plan, stage, builds, "3" * 64, expected=plan.digest())
        data = (stage / "selection.json").read_bytes()
        self.assertEqual(corpus.sha(data), digest)
        self.assertEqual(json.loads(data)["models"], plan.models)
        self.assertEqual(json.loads((stage / "audit.json").read_bytes()), plan.audit)
        for (model, profile), original in plan.decks.items():
            path = stage / "inputs" / model / profile / "input.nec"
            self.assertEqual(path.read_bytes(), original)

    def test_provenance_before_fetch_and_after_cache(self):
        self.index.write_bytes(self.index.read_bytes() + b" ")
        with (
            patch.object(fresh, "urlopen") as get,
            self.assertRaisesRegex(ValueError, "fingerprint"),
        ):
            fresh.fetch(self.index, self.cache)
        get.assert_not_called()
        self.index.write_bytes(reserve.encode(_index()))
        with (
            patch.object(catalog, "COMBINED_SHA256", "9" * 64),
            self.assertRaisesRegex(ValueError, "previous assessment"),
        ):
            fresh.fetch(self.index, self.cache)
        self.load()
        for data in (NOTICE, CONTROL):
            path = self.cache / "objects" / corpus.sha(data)
            path.write_bytes(b"x" * len(data))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                fresh._review(self.cache, _index(), set())
            path.write_bytes(data)
        for key in ("license", "credit", "notices"):
            index = _index()
            index["sources"][0][key] = ""
            with self.assertRaisesRegex(ValueError, "attribution"):
                fresh._review(self.cache, index, set())
        index = _index()
        index["sources"][0]["members"][1]["omit"] = ""
        with self.assertRaisesRegex(ValueError, "omission"):
            fresh._review(self.cache, index, set())

    def test_immutable_citations_and_inventory(self):
        source = _index()["sources"][0]
        source["gitlab_id"] = 42
        item = source["members"][0]
        commit = source["commit"]
        self.assertEqual(
            fresh._url(source, item),
            f"https://gitlab.com/example/fixture/-/blob/{commit}/inputs/test%20case.nec",
        )
        self.assertEqual(
            fresh._url(source, item, raw=True),
            "https://gitlab.com/api/v4/projects/42/repository/files/"
            f"inputs%2Ftest%20case.nec/raw?ref={commit}",
        )
        omitted = source["members"][1]
        for bad in (
            dict(commit="HEAD"),
            dict(inventory=r"\.deck$"),
            dict(members=[item, item]),
            dict(members=[dict(omitted, blob="")]),
            dict(members=[dict(omitted, bytes=0)]),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                list(fresh._objects(source | bad))

    def test_complete_numeric_program_and_drive_order(self):
        with_comment = CONTROL.replace(b"GE\n", b"CM Extra title byte \xfe\n\nGE\n")
        self.assertEqual(fresh._records(CONTROL), fresh._records(with_comment))
        for item in (b"SY wire=42", b"ZO 50", b"NH", b"NE", b"RP", b"XQ"):
            with self.subTest(item=item), self.assertRaises(ValueError):
                fresh._records(CONTROL.replace(b"GE\n", b"GE\n" + item + b"\n"))
        self.load()
        index = _index()
        item = index["sources"][0]["members"][0]
        no_trigger = CONTROL.replace(b"XQ\n", b"")
        item.update(_object(item["path"], no_trigger))
        (self.cache / "objects" / item["sha256"]).write_bytes(no_trigger)
        with self.assertRaisesRegex(ValueError, "no eligible historical profile"):
            fresh._review(self.cache, index, set())

    def test_history_splits_jobs_even_for_an_ineligible_prior_member(self):
        self.load()
        plan = fresh._review(self.cache, _index(), set())
        plan.decks.clear()
        # The earlier archive has an ASCII-only record reader.
        prior_input = CONTROL.replace(b"\xb0", b"deg")
        first = prior_input.replace(b".71", b".52")
        second = prior_input.replace(b".71", b".87")
        chain = first.replace(b"EN\n", b"NX\n") + second
        self.assertEqual(
            list(fresh._jobs(fresh._records(chain))),
            [fresh._records(first), fresh._records(second)],
        )
        with (
            patch.object(catalog, "prepare"),
            patch.object(catalog, "_index", return_value={"sources": []}),
            patch.object(reserve, "prepare"),
            patch.object(catalog, "combine", return_value=plan),
            patch.object(fresh.acquire, "external", return_value={"test case.nec": chain}),
        ):
            prior = fresh._history(None, self.cache)
        for data in (first, second):
            rows = fresh._records(data)
            self.assertIn(catalog._wire_shape(rows), prior)
            self.assertIn(reserve.physical_key(rows), prior)

    def test_independence_and_design_groups(self):
        self.load()
        plan = fresh._review(self.cache, _index(), set())
        audit = plan.audit[0]
        for field in ("original_sha256", "git_blob", "records", "geometry", "physical", "shape"):
            with self.assertRaisesRegex(ValueError, "overlaps"):
                fresh._review(self.cache, _index(), {audit[field]})
        for data in plan.decks.values():
            with self.assertRaisesRegex(ValueError, "overlaps"):
                fresh._review(self.cache, _index(), {corpus.sha(data)})
        index = _index()
        members = index["sources"][0]["members"]
        other = CONTROL.replace(b"GE\n", b"GW 6 3 1 0 0 1 0 .4 .0012\nGE\n")
        (self.cache / "objects" / corpus.sha(other)).write_bytes(other)
        members.append(
            _object("other.nec", other, family="controls", design="unit-test", review="Second wire")
        )
        with self.assertRaisesRegex(ValueError, "repeated"):
            fresh._review(self.cache, index, set())
        members[-1]["design"] = "distinct"
        plan = fresh._review(self.cache, index, set())
        self.assertEqual((len(plan.models), plan.summary()["families"]), (2, 1))

    def test_layout_detects_reflections_without_radius_or_tags(self):
        direct = corpus.records(b"GW 7 3 2 0 0 2 0 2 .001\nGW 54 4 -2 0 2 -2 0 0 .003\nGE\nEN\n")
        mirror = corpus.records(b"GW 1 5 1 0 0 1 0 1 .02\nGX 2 100\nGE\nEN\n")
        changed = corpus.records(b"GW 1 5 1 0 0 1 0 2 .02\nGX 2 100\nGE\nEN\n")
        self.assertIsNotNone(fresh._layout(direct))
        self.assertEqual(fresh._layout(direct), fresh._layout(mirror))
        self.assertNotEqual(fresh._layout(direct), fresh._layout(changed))
        self.assertIsNone(fresh._layout(fresh._records(CONTROL)))

    def test_workload_bounds_and_identity_history(self):
        self.load()
        plan = fresh._review(self.cache, _index(), set())
        record = plan.audit[0]
        for key, n in [
            ("equations", 1537),
            ("frequency_visits", 257),
            ("observation_bound", 250001),
        ]:
            audit = json.loads(reserve.encode(record))
            audit["free"]["sizes"][key] = n
            with self.assertRaisesRegex(ValueError, "bounds"):
                fresh._bounds(audit)
        audit["free"]["sizes"].update(equations=1024, frequency_visits=10, observation_bound=0)
        with self.assertRaisesRegex(ValueError, "bounds"):
            fresh._bounds(audit)
        with (
            patch.object(catalog, "prepare"),
            patch.object(
                catalog, "_index", return_value={"sources": [{"members": [{"blob": "ab" * 20}]}]}
            ),
            patch.object(reserve, "prepare"),
            patch.object(catalog, "combine", return_value=plan),
        ):
            prior = fresh._history(None, self.cache)
        self.assertIn("ab" * 20, prior)
        self.assertTrue({record[k] for k in ("physical", "geometry", "shape")} <= prior)
