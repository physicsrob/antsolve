"""Offline checks for blind catalog provenance, identity and input locks.

Only fabricated control bytes appear here. No held-out deck is opened.
"""

import hashlib
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import catalog, reserve
from compatibility.models import corpus

DATA = b"""CM \xb0 synthetic control
CE
GW 32 7 .100 .200 .300 .140 .230 .610 .00081
GE 0
FR 0 1 0 0 140
EX 0 32 4 0 1
RP 0 3 2 1000 0 0 15 90
EN
"""
NOTICE = b"Independent test notice\n"


def _object(path, data, **metadata):
    return dict(
        path=path,
        bytes=len(data),
        sha256=corpus.sha(data),
        blob=hashlib.sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest(),
        **metadata,
    )


def _source():
    source = dict(
        project="example/fixture",
        commit="1" * 40,
        credit="Test author",
        license="test-only",
        notices=[_object("notice.txt", NOTICE)],
        members=[
            _object(
                "input samples/example.nec", DATA, family="synthetic", review="Offline fixture"
            ),
            dict(path="omitted.nec", omit="Same family"),
        ],
    )
    return dict(format=1, sources=[source], prior=dict(records=[], geometry=[]))


def _expected(pin):
    plan = reserve.Plan([], [], [], {})
    source = _source()["sources"][0]
    record = source["members"][0]
    rows = corpus.records(DATA.partition(b"CE\n")[2])
    info = dict(
        index_sha256=pin,
        original_sha256=corpus.sha(DATA),
        git_blob=record["blob"],
        member=record["path"],
        credit=source["credit"],
        reuse=source["license"],
        review=record["review"],
        shape=catalog._wire_shape(rows),
    )
    reserve.register_model(
        plan,
        "catalog-" + corpus.sha(DATA)[:16],
        "catalog-synthetic",
        catalog._url(source, record),
        rows,
        info,
    )
    return plan


class CatalogTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / ".build"
        self.root.mkdir()
        self.sources = self.root / "objects"
        self.index = self.root / "private.json"
        data = reserve.encode(_source())
        self.index.write_bytes(data)
        self.pin = corpus.sha(data)
        self.expected = _expected(self.pin)
        locks = patch.multiple(catalog, INDEX_SHA256=self.pin, PLAN_SHA256=self.expected.digest())
        locks.start()
        self.addCleanup(locks.stop)

    def cache(self):
        with patch.object(catalog, "urlopen", side_effect=[BytesIO(NOTICE), BytesIO(DATA)]) as get:
            catalog.fetch(self.index, self.sources)
        self.assertEqual(get.call_count, 2)
        url = get.call_args.args[0]
        self.assertIn("1" * 40 + "/input%20samples/example.nec", url)
        self.assertTrue(url.startswith("https://raw.githubusercontent.com/"))

    def test_fetch_and_complete_program_identity(self):
        self.cache()
        actual = catalog.prepare(self.sources)
        self.assertEqual(actual.digest(), self.expected.digest())
        self.assertEqual(actual.decks, self.expected.decks)
        self.assertEqual(len(actual.decks), 2)
        self.assertEqual(
            [
                r[0]
                for r in corpus.records(
                    next(v for (_, p), v in actual.decks.items() if p == "free")
                )
            ],
            ["GW", "GE", "FR", "EX", "RP", "EN"],
        )
        with self.assertRaises(FileExistsError):
            catalog.fetch(self.index, self.sources)

    def test_reject_malformed_index_before_request(self):
        self.index.write_bytes(self.index.read_bytes() + b" ")
        with (
            patch.object(catalog, "urlopen") as get,
            self.assertRaisesRegex(ValueError, "fingerprint"),
        ):
            catalog.fetch(self.index, self.sources)
        get.assert_not_called()

    def test_object_digests_not_just_lengths(self):
        self.cache()
        for original in (NOTICE, DATA):
            path = self.sources / "objects" / corpus.sha(original)
            path.write_bytes(b"X" + original[1:])
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                catalog.prepare(self.sources)
            path.write_bytes(original)
        item = _object("test", DATA)
        with self.assertRaisesRegex(ValueError, "Git blob"):
            catalog._check({**item, "blob": "f" * 40}, DATA)

    def test_reject_history_overlap_and_changed_plan(self):
        self.cache()
        with (
            patch.object(catalog, "PLAN_SHA256", "d" * 64),
            self.assertRaisesRegex(ValueError, "selection changed"),
        ):
            catalog.prepare(self.sources)
        index = _source()
        index["prior"]["geometry"].append(self.expected.audit[0]["geometry"])
        raw = reserve.encode(index)
        (self.sources / "index.json").write_bytes(raw)
        with (
            patch.object(catalog, "INDEX_SHA256", corpus.sha(raw)),
            self.assertRaisesRegex(ValueError, "overlap"),
        ):
            catalog.prepare(self.sources)

    def test_layout_identity_ignores_axes_segment_order_and_units(self):
        a = corpus.records(b"GW 1 3 0 0 0 1 0 0 .007\nGW 2 7 1 0 0 1 2 0 .01\nGE\nEN\n")
        b = corpus.records(b"GW 9 9 1 2 0 5 2 0 .02\nGW 8 4 5 2 0 5 0 0 .014\nGE\nEN\n")
        self.assertEqual(catalog._wire_shape(a), catalog._wire_shape(b))
        self.assertNotEqual(catalog._wire_shape(a), catalog._wire_shape(a[:1]))
        self.assertIsNone(catalog._wire_shape(corpus.records(b"GA 1 10 .1 0 180 .001\nGE\nEN\n")))

    def test_review_scope(self):
        for suffix in (b"GN 2 0 0 0 4 .001", b"ZO 50"):
            with self.assertRaises(ValueError):
                catalog._review(
                    corpus.records(b"GW 1 7 0 0 -.1 0 0 .2 .001\nGE\n" + suffix + b"\nEN\n")
                )

    def test_combined_lock_and_cross_reserve_identity(self):
        primary = reserve.Plan([], [], [], {})
        rows = corpus.records(b"GW 3 7 .1 .2 .3 .2 .4 .71 .0012\nGE\nEX 0 3 4 0 1\nXQ\nEN\n")
        reserve.register_model(primary, "control", "first", "synthetic", rows, {})
        a, b = primary, self.expected
        expected = reserve.Plan(
            a.models + b.models, a.audit + b.audit, a.ground + b.ground, a.decks | b.decks
        )
        with patch.object(reserve, "PLAN_SHA256", primary.digest()):
            with patch.object(catalog, "COMBINED_SHA256", expected.digest()):
                self.assertEqual(catalog.combine(a, b).digest(), expected.digest())
            with self.assertRaisesRegex(ValueError, "combined model"):
                catalog.combine(a, b)
        with (
            patch.object(reserve, "PLAN_SHA256", b.digest()),
            self.assertRaisesRegex(ValueError, "overlap"),
        ):
            catalog.combine(b, b)
        b.audit[0]["review"] = "altered after screening"
        with self.assertRaisesRegex(ValueError, "unrecognized"):
            catalog.combine(a, b)
