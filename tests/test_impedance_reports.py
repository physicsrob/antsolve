"""NEC-2 input impedance summaries from approved free-space wire controls."""

import csv
from dataclasses import replace
import os
from pathlib import Path
import unittest

from compatibility import impedance_reports as impedance, reports
from compatibility.acceptance.inventory import fixtures
from compatibility.fortran.build import sha
from compatibility.fortran.pilot import listing_hash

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
