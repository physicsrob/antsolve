"""Offline checks. Only the explicit replay entry point starts a legacy process."""

from collections import Counter
import unittest

from compatibility.fortran.driver import Guarded
from compatibility.historical.replay import blocks
from compatibility.models import corpus
from compatibility.surfaces import ADDITIONS, HERE, fixed, inspect, models
from compatibility.surfaces.catalog import catalog
from compatibility.surfaces.listing import changes, tables
from compatibility.surfaces.replay import single


def evidence(name):
    return corpus.table(HERE / (name + ".tsv"))


class TestSurfaces(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.index, cls.todo = catalog()

    def test_inventory(self):
        counts = Counter(r["study"] for r in self.index)
        self.assertEqual(counts, dict(paper_tables=6, historical=15, surfaces=13, guarded=5))
        self.assertEqual(set(self.todo), ADDITIONS)
        self.assertEqual(len(set(r["name"] for r in self.index)), 39)
        for case, r in zip(self.index, evidence("index"), strict=True):
            for k, v in case.items():
                if v != "-":
                    self.assertEqual(str(v), r[k])
        guarded = {r["name"]: r["reason"] for r in self.index if r["study"] == "guarded"}
        self.assertEqual(sum("PL" in v for v in guarded.values()), 4)
        self.assertIn("552", guarded["funet-ra20x4"])
        self.assertIn("361", guarded["funet-tonna"])

    def test_guard(self):
        model = next(m for m in models() if m["name"] == "test299")
        with self.assertRaisesRegex(ValueError, "changed"):
            fixed(b"CE\nEN\n", model)
        for name, a, b, reason in [
            ("udel-patch10", b"SM  2    2", b"SM 99    2", "matrix"),
            ("udel-patch10", b"SM  2    2", b"SM 99   20", "geometry"),
            ("udel-patch10", b"EX  0    1   11", b"EX  0    1   22", "port"),
            ("funet-lpda", b"TL  4    4", b"TL  4    8", "port"),
            ("funet-lpda", b" 1001", b" 1101", "radiation"),
            ("udel-patch10", b"SC  0", b"GE  0", "sequence"),
        ]:
            deck, _ = self.todo[name]
            with self.subTest(name=name, reason=reason), self.assertRaisesRegex(Guarded, reason):
                inspect(deck.replace(a, b, 1))
        deck, _ = self.todo["udel-patch10"]
        # Put the dipole on a cube face. Automatic subdivision would invalidate M.
        lines = deck.splitlines()
        lines[1] = lines[1][:10] + b"       0.2" + lines[1][20:40] + b"       0.2" + lines[1][50:]
        with self.assertRaisesRegex(Guarded, "contact"):
            inspect(b"\n".join(lines))

    def test_shapes_and_storage(self):
        plans = {k: p for k, (_, p) in self.todo.items()}
        self.assertEqual(plans["udel-patch02"].sections, (("patch", 8), ("pattern", 703)) * 3)
        self.assertEqual(plans["udel-patch08"].feeds, ((1, 11), (2, 32)))
        self.assertEqual(len(plans["funet-lpda"].terminals), 9)
        self.assertEqual(plans["funet-lpda"].terminals[-1], (3, 4))
        self.assertEqual(plans["funet-quad"].range_m, 10000)
        self.assertEqual(blocks(plans["test299"].equations), (50, 6, 5))
        self.assertEqual(blocks(plans["udel-patch05"].equations), (24, 9, 6))

    def test_fields(self):
        a = ("0.", "0.", "-999.99", "0.", "0.", "1.", "90.", "LINEAR", "1.", "0.", "0.", "0.")
        b = ("-0.", "0.", "-182.09", "0.", "0.", "1.", "-90.", "RIGHT", "1.", "0.", "0.", "0.")
        diff = list(changes([("pattern", a)], [("pattern", b)]))
        self.assertEqual([r["field"] for r in diff], ["theta", "first_dB", "tilt", "sense"])
        self.assertEqual([r["signed_zero"] for r in diff], [1, 0, 0, 0])
        with self.assertRaises(ValueError):
            list(changes([("pattern", a)], [("pattern", b[:-1])]))

    def test_missing_output(self):
        with self.assertRaisesRegex(ValueError, "short section"):
            tables("", self.todo["udel-patch02"][1])
        with self.assertRaisesRegex(ValueError, "finite-range header"):
            tables(
                " " * 54
                + "RANGE= 1.000000E+03 METERS\n"
                + " " * 54
                + "EXP(-JKR)/R= 1.00000E-03 AT PHASE-240.64 DEGREES\n\n",
                self.todo["funet-quad"][1],
            )
        with self.assertRaisesRegex(ValueError, "line count"):
            tables("", self.todo["funet-lpda"][1])

    def test_diagnostic_identity(self):
        records = {row["name"]: row["input_sha256"] for row in evidence("fingerprints")}
        for name, (deck, plan) in self.todo.items():
            self.assertEqual(corpus.sha(deck), records.pop(name))
            if len(plan.mhz) == 1:
                continue
            for f in plan.mhz:
                trial, new = single(deck, plan, f)
                self.assertEqual(new.mhz, (f,))
                self.assertEqual(corpus.sha(trial), records.pop(f"{name}-single-{f}"))
                self.assertEqual(
                    sum(a != b for a, b in zip(deck.splitlines(), trial.splitlines(), strict=True)),
                    1,
                )
        self.assertFalse(records)

    def test_totals(self):
        rows = evidence("comparisons")
        self.assertEqual(sum(int(r["fields"]) for r in rows), 166549)
        self.assertEqual(sum(int(r["directions"]) for r in rows), 12358)
        self.assertEqual(sum(int(r["differences"]) for r in rows), 1936)
        self.assertEqual(
            sum(int(r["directions"]) for r in evidence("index") if r["study"] != "guarded"), 23547
        )
        for name in ("total_gain", "feed", "wire", "terminal"):
            self.assertEqual(sum(int(r[name + "_diffs"]) for r in rows), 0)
        for r in rows:
            self.assertEqual(
                int(r["differences"]),
                sum(
                    int(v) for k, v in r.items() if k.endswith("_diffs") and k != "total_gain_diffs"
                ),
            )
        tests = evidence("sweeps")
        self.assertEqual(
            [int(t["sweep_core_vs_dx"]) for t in tests if t["name"] == "udel-patch10"],
            [0, 447, 402],
        )
        self.assertEqual({t["fresh_core_vs_dx"] for t in tests}, {"0"})
