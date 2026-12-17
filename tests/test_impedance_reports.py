"""NEC-2 input impedance summaries from approved free-space wire controls."""

import csv
from dataclasses import replace
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from compatibility import impedance_reports as impedance, reports
from compatibility.acceptance import compare, reserve
from compatibility.acceptance.inventory import fixtures
from compatibility.acceptance.reserve_cards import serialize
from compatibility.contracts.probes import ELEVATED
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.limits import PROFILES, input_bytes
from compatibility.models.corpus import records
from compatibility.surface_reports import read_report

# Two-frequency ex75 excerpt. The sweep40_1 control has the same first two
# impedances and selects the first magnitude as its automatic scale.
HEADER = """                                             SOURCE SEGMENT NO.   4
                                             NORMALIZATION FACTOR= 7.50000E+01

       FREQ.             -  -  UNNORMALIZED IMPEDANCE  -  -                     -  -  NORMALIZED IMPEDANCE  -  -
                   RESISTANCE    REACTANCE      MAGNITUDE    PHASE       RESISTANCE    REACTANCE      MAGNITUDE    PHASE
        MHZ           OHMS          OHMS           OHMS     DEGREES                                               DEGREES

"""
ROWS = """     250.000     5.04108E+01  -1.16965E+02    1.27366E+02   -66.68     6.72144E-01  -1.55953E+00    1.69821E+00   -66.68
     251.000     5.09330E+01  -1.13502E+02    1.24407E+02   -65.83     6.79106E-01  -1.51337E+00    1.65875E+00   -65.83
"""
AUTO = """     250.000     5.04108E+01  -1.16965E+02    1.27366E+02   -66.68     3.95795E-01  -9.18339E-01    1.00000E+00   -66.68
     251.000     5.09330E+01  -1.13502E+02    1.24407E+02   -65.83     3.99895E-01  -8.91153E-01    9.76765E-01   -65.83
"""


def example(text=HEADER + ROWS, scale=75.0, kind=0):
    lines = text.splitlines()
    layout = lines.copy()
    tables, end = impedance._section(lines, 0, "INPUT IMPEDANCE DATA", layout, (1, 3, "XQ", 251.0))
    if end != len(lines):
        raise AssertionError("unexpected partial summary")
    controls = (
        (1, 1, "FR", (0, 2, 0, 0), (250.0, 1.0, 0.0, 0.0, 0.0, 0.0)),
        (1, 2, "EX", (kind, 1, 4, 1), (1.0, 0.0, scale, 0.0, 0.0, 0.0)),
        (1, 3, "XQ", (0,) * 4, (0.0,) * 6),
        (1, 4, "EN", (0,) * 4, (0.0,) * 6),
    )
    feeds = tuple(
        reports.Table(1, 3, "XQ", mhz, "feed", 120, ((1, 4, 1.0, 0.0, 0.0, 0.0, r, x),))
        for mhz, r, x in ((250.0, 50.4108, -116.965), (251.0, 50.933, -113.502))
    )
    return reports.Report(controls, feeds + tables, (), tuple(layout))


class ImpedanceSummaryTests(unittest.TestCase):
    def test_explicit_and_peak_normalization(self):
        for kind in (0, 5):
            ref = impedance.validate(example(kind=kind))
            factor, data = ref.tables[-2:]
            self.assertEqual(factor.identity, (1, 3, "XQ", 251.0, "impedance_reference"))
            self.assertEqual(factor.rows, ((4, 75.0),))
            self.assertEqual(data.identity, (1, 3, "XQ", 251.0, "impedance"))
            self.assertEqual(
                data.rows[0],
                (250.0, 50.4108, -116.965, 127.366, -66.68, 0.672144, -1.55953, 1.69821, -66.68),
            )
            self.assertEqual(ref.layout[1], ("impedance_reference", 78))
            self.assertEqual(ref.layout[-1], ("impedance", 120))
            self.assertTrue(impedance.formats_match("impedance", ROWS.splitlines()[1]))
            self.assertTrue(impedance.formats_match("impedance_reference", HEADER.splitlines()[1]))
            auto = example(HEADER.replace("7.50000E+01", "1.27366E+02") + AUTO, 0.0, kind)
            impedance.validate(auto)
            self.assertEqual(auto.tables[-1].rows[0][7], 1.0)

    def test_column_integrity_and_cross_checks(self):
        bad_precision = ROWS.replace("5.04108E+01", "5.04108D+01")
        self.assertFalse(impedance.formats_match("impedance", bad_precision.splitlines()[0]))
        for malformed in (
            HEADER,
            HEADER.replace("MHZ", "KHZ") + ROWS,
            HEADER.replace("NO.   4", "NO.   5") + ROWS,
            HEADER.replace("7.50000E+01", "7.50100E+01") + ROWS,
            HEADER.replace("7.50000E+01", "0.00000E+00") + ROWS,
            HEADER + bad_precision,
            HEADER + ROWS[1:],
            HEADER + ROWS.replace("     250.000", "    250.000 "),
            HEADER + ROWS.replace("250.000", "250.400"),
            HEADER + ROWS.replace("     5.04108", "  1  5.04108"),
            HEADER + ROWS.replace("5.04108E+01", "5.06108E+01"),
            HEADER + ROWS.replace("1.27366E+02", "1.27266E+02"),
            HEADER + ROWS.replace("-66.68", "-66.65"),
            HEADER + ROWS.replace("1.69821E+00", "1.69841E+00"),
            HEADER + ROWS.replace("-65.83", "-65.85", 1),
            HEADER + ROWS.splitlines()[0],
            HEADER + ROWS + ROWS,
        ):
            with self.subTest(text=malformed), self.assertRaises(ValueError):
                impedance.validate(example(malformed))

    def test_summary_belongs_to_the_last_feed_of_the_last_frequency(self):
        r = example()
        a, b, ref, z = r.tables
        for tables in (
            (a, b),
            (a, b, ref),
            (a, b, ref, z, ref, z),
            (a, ref, z, b),
            (b, a, ref, z),
            (a, b, ref, replace(z, frequency_mhz=250.0)),
            (a, replace(b, rows=(*b.rows, *a.rows)), ref, z),
        ):
            with self.subTest(tables=tables), self.assertRaises(ValueError):
                impedance.validate(replace(r, tables=tables))
        impedance.validate(replace(r, tables=(a, replace(b, rows=(*a.rows, *b.rows)), ref, z)))
        fr, ex, xq, en = r.controls
        once = (1, 1, "FR", (0, 1, 0, 0), fr[-1])
        single = replace(r, controls=(once, ex, xq, en))
        with self.assertRaises(ValueError):
            impedance.validate(single)
        impedance.validate(replace(single, tables=(a,)))

    def test_single_requires_matching_input_and_ordered_solution(self):
        r = example()
        fr, ex, xq, en = r.controls
        fr = (1, 1, "FR", (0, 1, 0, 0), fr[-1])
        feed = r.tables[0]
        segment = reports.Table(1, 0, "GE", 0.0, "segment", 100, ())
        frequency, current, power = (
            replace(feed, kind=k) for k in ("frequency", "current", "power")
        )
        tables = segment, frequency, feed, current, power
        controls = ["FR 0 1 0 0 250 1", "EX 0 1 4 1 1 0 75", "XQ"]
        for program, width in (("nec", 36), ("nec2dx", 45)):
            layout = ("",) * 4 + (" " * 33 + "*" * width,)
            single = reports.Report((fr, ex, xq, en), tables, (), layout)
            deck = input_bytes(program, controls)
            self.assertTrue(impedance.verified_single(single, deck))
            self.assertFalse(impedance.verified_single(replace(single, layout=("",) * 5), deck))
            for bad in (
                None,
                deck.replace(b"GE", b"XX"),
                deck.replace(b"XQ", b"RP"),
                deck.replace(b"75.", b"50."),
                input_bytes(program, [controls[0], "EX 0 1 4 0 1 0 75", "XQ"]),
                input_bytes(program, ["FR 0 2 0 0 250 1", *controls[1:]]),
                input_bytes(program, [*controls, "XQ"]),
            ):
                with self.subTest(program=program, deck=bad):
                    self.assertFalse(impedance.verified_single(single, bad))
            for changed in (
                tables[:-1],
                tables[:2] + tables[3:],
                tables[:2] + (current, feed, power),
                tables + (feed,),
                tables + r.tables[-2:],
                tables + (r.tables[-1],),
                tables[:2] + (replace(feed, trigger="RP"), current, power),
                tables[:2] + (replace(feed, card_number=4), current, power),
                tables[:2] + (replace(feed, frequency_mhz=251.0), current, power),
                tables[:2] + (replace(feed, rows=feed.rows * 2), current, power),
                tables[:2] + (replace(feed, rows=((1, 4, 0.0, 1.0),)), current, power),
                tables[:2] + (replace(feed, kind="RP"),) + tables[2:],
            ):
                self.assertFalse(impedance.verified_single(replace(single, tables=changed), deck))


@unittest.skipUnless(
    os.environ.get("NECNEO_SINGLE_EX_BUILD"), "requires both pinned Fortran builds"
)
class NativeSingleFrequencyTests(unittest.TestCase):
    """Small straight-wire cases in free space or above finite ground."""

    def setUp(self):
        self.build = Path(os.environ["NECNEO_SINGLE_EX_BUILD"]).resolve()
        reserve.build_hashes(self.build)
        base = Path(reports.__file__).parent
        fixed = json.loads((base / "printed/build.json").read_bytes())["executables"]["nec"]
        self.assertEqual(digest(self.build / "printed/nec.f"), fixed["source_sha256"])
        sources = json.loads((base / "fortran/build.json").read_bytes())["sources"]
        for name in ("dx/nec2dx.f", "dx/NEC2DPAR.INC"):
            self.assertEqual(
                digest(self.build / "reference/sources" / name), sources[name]["build_sha256"]
            )

    def native(self, program, controls, *, elevated=False):
        fixed = program == "nec"
        if elevated:
            rows = records("\n".join([ELEVATED, "GE 1", *controls, "EN"]).encode("ascii"))
            source, _ = serialize(rows, "fixed" if fixed else "free")
        else:
            source = input_bytes(program, controls)
        deck, ground = driver.prepare(source, PROFILES[program])
        self.assertIsNone(ground)
        binary = self.build / ("printed" if fixed else "reference") / program
        with TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "case.nec").write_bytes(deck)
            driver.invoke(binary, deck if fixed else driver.INPUT, work, timeout=5)
            self.assertFalse((work / f"{program}.stderr").read_bytes())
            text = (work / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
        result = compare(text, text, deck=deck)
        self.assertTrue(result.passed, result.note)
        return deck, text, read_report(text)

    def test_single_bypasses_summary_for_each_trigger(self):
        fr, auto = "FR 0 1 0 0 250 1", "EX 0 1 4 1 1"
        rp = "RP 0 3 1 1000 0 0 45"
        for program in ("nec", "nec2dx"):
            _, _, plain = self.native(program, [fr, "EX 0 1 4 0 1", "XQ"])
            for cards in (
                [fr, auto, "XQ"],
                [fr, auto + " 0 75", "XQ"],
                [fr, auto, "XQ", rp, rp, "XQ"],
                [auto, fr, rp],
                [fr, auto, "NE 0 1 1 1 0 0 .3"],
                [fr, auto, "NH 0 1 1 1 0 0 .3"],
                ["FR 0 0 0 0 250", auto, "XQ 1"],
                ["FR 1 1 0 0 250 1", auto, "XQ"],
                [auto, "XQ"],
            ):
                with self.subTest(program=program, cards=cards):
                    deck, text, report = self.native(program, cards)
                    self.assertNotIn("INPUT IMPEDANCE DATA", text)
                    self.assertTrue(impedance.verified_single(report, deck))
                    (feed,) = [t for t in report.tables if t.kind == "feed"]
                    baseline = next(t for t in plain.tables if t.kind == "feed")
                    if cards[0] == fr:
                        self.assertEqual(feed.rows, baseline.rows)

    def test_finite_ground_and_following_cuts(self):
        controls = [
            "FR 0 1 0 0 250",
            "GN 0 0 0 0 13 .005",
            "EX 0 1 4 1 1",
            "XQ",
            "RP 0 3 1 1000 0 0 45",
            "RP 0 1 3 1000 60 0 0 45",
            "XQ",
        ]
        for program in ("nec", "nec2dx"):
            deck, text, report = self.native(program, controls, elevated=True)
            self.assertTrue(impedance.verified_single(report, deck))
            self.assertEqual([t.card_number for t in report.tables if t.kind == "RP"], [5, 6])
            lines = text.splitlines(keepends=True)
            del lines[report.layout.index(("complex dielectric constant",))]
            bad = "".join(lines)
            self.assertFalse(compare(bad, bad, deck=deck).passed)

    def test_summary_and_trigger_corruption_never_passes(self):
        ex = "EX 0 1 4 1 1 0 75"
        for program in ("nec", "nec2dx"):
            one, single, _ = self.native(program, ["FR 0 1 0 0 250 1", ex, "XQ"])
            two, sweep, report = self.native(program, ["FR 0 2 0 0 250 1", ex, "XQ"])
            self.assertEqual(report.tables[-2].rows, ((4, 75.0),))
            self.assertEqual(len(report.tables[-1].rows), 2)
            end = " ***** DATA CARD NO.  4   EN"
            start = sweep.rindex("\n", 0, sweep.index("INPUT IMPEDANCE DATA")) + 1
            summary = sweep[start : sweep.index(end)]
            first = single.index("- - - ANTENNA INPUT PARAMETERS")
            second = single.index("- - - CURRENTS AND LOCATION")
            last = single.index("- - - POWER BUDGET")
            reordered = single[:first] + single[second:last] + single[first:second] + single[last:]
            lines = single.splitlines(keepends=True)
            del lines[read_report(single).layout.index(("current", reports.CUTS["current"][-1]))]
            self.assertFalse(compare(single, single).passed)
            self.assertFalse(compare(single, single, deck=two).passed)
            for deck, good, bad in (
                (one, single, single.replace(end, summary + end)),
                (one, single, single.replace("   XQ   0", "   RP   0")),
                (one, single, single.replace("FREQUENCY= 2.5000E+02", "FREQUENCY= 2.5100E+02")),
                (one, single, reordered),
                (one, single, "".join(lines)),
                (one, single, single[:last] + single[single.index(end) :]),
                (two, sweep, sweep.replace(summary, "")),
                (two, sweep, sweep.replace(summary, summary * 2)),
            ):
                with self.subTest(program=program, summary=bad.count("INPUT IMPEDANCE DATA")):
                    self.assertNotEqual(good, bad)
                    self.assertFalse(compare(good, bad, deck=deck).passed)
                    self.assertFalse(compare(bad, bad, deck=deck).passed)
            # Recognition still routes ordinary data through all numerical and layout gates.
            bad_z = single.replace("5.04108E+01", "4.04108E+01")
            self.assertFalse(compare(single, bad_z, deck=one).numerical)
            bad_units = single.replace("IMPEDANCE (OHMS)", "IMPEDANCE (OHM )")
            self.assertFalse(compare(single, bad_units, deck=one).layout)


@unittest.skipUnless(os.environ.get("NECNEO_STUDY"), "requires the archived native reports")
class HistoricalImpedanceTests(unittest.TestCase):
    def test_native_wire_sweeps(self):
        root = Path(os.environ["NECNEO_STUDY"])
        examples = {
            "limits": (
                ("nec", "nec2dx"),
                {"explicit_ohms": 50.0, "sweep40_1": 127.366, "sweep41_0": None},
            ),
            "impedance": (("nec", "nec2dx-bz"), {"ex75": 75.0}),
        }
        total = 0
        for suite, (programs, names) in examples.items():
            with (Path(reports.__file__).parent / suite / "results.tsv").open() as f:
                pins = {(r["program"], r["case"]): r for r in csv.DictReader(f, delimiter="\t")}
            for program in programs:
                for name, factor in names.items():
                    with self.subTest(program=program, name=name):
                        pin = pins[program, name]
                        path = root / suite / program / name
                        source = (
                            path / ("nec.stdin" if program == "nec" else "case.nec")
                        ).read_bytes()
                        self.assertEqual(sha(source), pin.get("sent_sha256", pin["input_sha256"]))
                        native = (
                            path / ("nec.stdout" if program == "nec" else "case.out")
                        ).read_text("ascii")
                        self.assertEqual(listing_hash(native), pin["listing_sha256"])
                        r = impedance.validate(
                            reports.read_report(native, extra_section=impedance._section)
                        )
                        summary = [t for t in r.tables if t.kind.startswith("impedance")]
                        if factor is None:
                            self.assertFalse(summary)
                            continue
                        ref, z = summary
                        self.assertEqual(ref.rows, ((4, factor),))
                        self.assertEqual(len(z.rows), 2 if name == "ex75" else 40)
                        total += len(z.rows)
        self.assertEqual(total, 164)

    def test_starred_discontinuity_source_in_guide_example_2(self):
        root = Path(os.environ["NECNEO_STUDY"])
        for case in fixtures("public", names=("guide01-04",)):
            _, text = case.load(root)
            raw = reports.read_report(
                text, extra_section=impedance._section, allow_discontinuity=True
            )
            r = impedance.validate(raw)
            ref, z = [t for t in r.tables if t.kind.startswith("impedance")]
            self.assertEqual(z.identity, (2, 3, "XQ", 300.0, "impedance"))
            self.assertEqual(ref.rows, ((5, 50.0),))
            self.assertEqual([row[0] for row in z.rows], [200.0, 250.0, 300.0])
            self.assertEqual(r.layout.count(("feed_discontinuity", 120)), 4)
