"""Read wire RP 1 output without the candidate parser, writer or solver.

Short excerpts from the pinned January 1981 build use a tilted seven-segment
wire, ordinary finite ground, three heights and two azimuths.
"""

import os
from pathlib import Path
import unittest

from compatibility import ground_wave_reports as ground, reports

CONTROLS = """ ***** DATA CARD NO.  1   GN   0     0     0     0  1.30000E+01  5.00000E-03  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  2   FR   0     1     0     0  1.49900E+02  1.00000E+01  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  3   EX   0     1     4     0  1.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  4   RP   1     3     2     0  1.25000E+00  1.50000E+01  7.50000E-01  3.75000E+01  1.00000E+02  0.00000E+00
"""
SOLUTION = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 1.4990E+02 MHZ
                                    WAVELENGTH= 2.0000E+00 METERS

                                          - - - ANTENNA INPUT PARAMETERS - - -

   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER
   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)
     1     4 1.00000E+00 0.00000E+00 2.14157E-03-3.21726E-03 1.43372E+02 2.15387E+02 2.14157E-03-3.21726E-03 1.07078E-03
"""
HEADER = """                             - - - RADIATED FIELDS NEAR GROUND - - -

        - - - LOCATION - - -          - - E(THETA) - -        - - E(PHI) - -        - - E(RADIAL) - -
       RHO      PHI         Z            MAG      PHASE         MAG      PHASE         MAG      PHASE
     METERS   DEGREES    METERS        VOLTS/M   DEGREES      VOLTS/M   DEGREES      VOLTS/M   DEGREES

"""
ROWS = """      100.00    15.00       1.25     2.6900E-04    11.75    2.4536E-05   -80.32    4.7357E-05   148.31
      100.00    15.00       2.00     3.4988E-04    22.70    3.9043E-05   -81.01    4.4472E-05   145.85
      100.00    15.00       2.75     4.3693E-04    27.06    5.3473E-05   -83.53    4.1712E-05   142.37
      100.00    52.50       1.25     2.7736E-04    27.39    4.3713E-05   115.28    4.8878E-05   163.86
      100.00    52.50       2.00     3.6077E-04    38.34    6.9624E-05   114.66    4.5955E-05   161.35
      100.00    52.50       2.75     4.5053E-04    42.69    9.5396E-05   112.18    4.3160E-05   157.82
"""
SECOND_SOLUTION = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 1.5990E+02 MHZ
                                    WAVELENGTH= 1.8749E+00 METERS

                                          - - - ANTENNA INPUT PARAMETERS - - -

   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER
   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)
     1     4 1.00000E+00 0.00000E+00 1.51352E-03-2.50469E-03 1.76726E+02 2.92460E+02 1.51352E-03-2.50469E-03 7.56762E-04
"""
SECOND_ROWS = """      100.00    15.00       1.25     2.2217E-04  -109.51    2.1980E-05   155.72    3.7851E-05    24.99
      100.00    15.00       2.00     2.9323E-04   -98.89    3.4986E-05   154.80    3.5524E-05    22.40
      100.00    15.00       2.75     3.6877E-04   -95.02    4.7920E-05   152.02    3.3292E-05    18.73
      100.00    52.50       1.25     2.2972E-04   -92.87    3.9262E-05    -7.66    3.9181E-05    41.52
      100.00    52.50       2.00     3.0321E-04   -82.27    6.2546E-05    -8.52    3.6819E-05    38.87
      100.00    52.50       2.75     3.8132E-04   -78.40    8.5699E-05   -11.27    3.4556E-05    35.13
"""
REUSE = """ ***** DATA CARD NO.  5   RP   1     0     0     0  2.00000E+00  2.60000E+01  0.00000E+00  0.00000E+00  3.00000E+02  0.00000E+00
"""
SINGLE_ROW = """      300.00    26.00       2.00     3.9716E-05    28.18    7.7394E-07   -72.72    5.4623E-06   150.48
"""
END = """ ***** DATA CARD NO.  5   EN   0     0     0     0  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00

 RUN TIME =     0.001
"""
FIRST = SOLUTION + "\n" + HEADER + ROWS
SECOND = SECOND_SOLUTION + "\n" + HEADER + SECOND_ROWS
SINGLE = CONTROLS + FIRST + "\n" + END
SWEEP = CONTROLS.replace("FR   0     1", "FR   0     2") + FIRST + "\n" + SECOND + END


def read(text):
    return ground.validate(reports.read_report(text, extra_section=ground._section))


def waves(text):
    return [t for t in read(text).tables if t.kind == "ground_wave"]


class GroundWaveReaderTests(unittest.TestCase):
    def test_finite_ground_columns_units_and_order(self):
        report = read(SINGLE.replace("\n", "\r\n"))
        table = report.tables[-1]
        self.assertEqual(table.identity, (1, 4, "RP", 149.9, "ground_wave"))
        self.assertEqual(report.layout.count(("ground_wave", 102)), 6)
        self.assertEqual(table.labels, tuple(HEADER.splitlines()[1:]))
        self.assertEqual(
            [row[:3] for row in table.rows],
            [(100, phi, z) for phi in (15, 52.5) for z in (1.25, 2, 2.75)],
        )
        self.assertEqual(
            table.rows[0], (100, 15, 1.25, 2.69e-4, 11.75, 2.4536e-5, -80.32, 4.7357e-5, 148.31)
        )
        self.assertEqual(len(table.rows[0]), len(ground.COLUMNS))
        for row in ROWS.splitlines():
            self.assertTrue(ground.formats_match("ground_wave", row))

    def test_sweep_without_blank_before_en(self):
        a, b = waves(SWEEP)
        self.assertEqual((a.frequency_mhz, b.frequency_mhz), (149.9, 159.9))
        self.assertEqual(b.rows[-1][-2:], (3.4556e-5, 35.13))
        for old, new in (
            (SECOND, ""),
            (SECOND, FIRST),
            (SECOND_SOLUTION, ""),
            ("1.5990E+02 MHZ", "1.6990E+02 MHZ"),
            ("FR   0     2", "FR   0     1"),
        ):
            with self.subTest(old=old[:40]), self.assertRaises(ValueError):
                read(SWEEP.replace(old, new, 1))
        # A zero frequency step can hide a dropped frequency header and feed.
        repeated = SWEEP.replace("1.00000E+01", "0.00000E+00")
        with self.assertRaises(ValueError):
            read(repeated.replace(SECOND_SOLUTION, ""))

    def test_reused_solution_and_zero_counts(self):
        text = (
            CONTROLS.replace("FR   0     1", "FR   0     0")
            + FIRST
            + "\n"
            + REUSE
            + HEADER
            + SINGLE_ROW
            + "\n"
            + END.replace("NO.  5", "NO.  6")
        )
        _, single = waves(text)
        self.assertEqual(single.identity, (1, 5, "RP", 149.9, "ground_wave"))
        self.assertEqual(single.rows[0][:3], (300, 26, 2))
        with self.assertRaises(ValueError):
            read(text.replace(HEADER + SINGLE_ROW, ""))

    def test_full_width_radius_and_height_above_90_metres(self):
        # The guide's 100 km radius fills all nine columns. RP 1 uses Z in metres.
        lines = ROWS.splitlines()[:3]
        rows = "".join(
            "   100000.00" + line[12:23] + f"{z:9.2f}" + line[32:] + "\n"
            for z, line in zip((101, 101.75, 102.5), lines, strict=True)
        )
        controls = (
            CONTROLS.replace("RP   1     3     2", "RP   1     3     1")
            .replace("1.25000E+00", "1.01000E+02")
            .replace("1.00000E+02", "1.00000E+05")
        )
        (table,) = waves(controls + SOLUTION + "\n" + HEADER + rows + END)
        self.assertEqual(table.rows[-1][:3], (100000, 15, 102.5))

    def test_bad_rows_labels_and_controls(self):
        first, second, *_ = ROWS.splitlines(keepends=True)
        for old, new in (
            ("RADIATED FIELDS NEAR GROUND", "OTHER RESULTS"),
            ("E(RADIAL)", "E(Z)"),
            ("VOLTS/M", "AMPS/M"),
            ("RHO      PHI", "PHI      RHO"),
            ("RP   1", "RP   0"),
            ("RP   1", "XQ   1"),
            ("RP   1     3", "RP   1     2"),
            ("100.00    15.00", "101.00    15.00"),
            ("52.50 ", "52.51 "),
            ("1.25 ", "1.26 "),
            ("2.6900E-04", "       NaN"),
            (" 2.6900E-04", "-2.6900E-04"),
            ("148.31", "******"),
            (first, first[1:]),
            (first, first[:12] + "1" + first[13:]),
            (first + second, second + first),
            (first, ""),
            (first, first * 2),
            (ROWS, ""),
            (HEADER + ROWS, ""),
            (HEADER + ROWS, (HEADER + ROWS + "\n") * 2),
        ):
            with self.subTest(old=old[:50], new=new[:50]), self.assertRaises(ValueError):
                read(SINGLE.replace(old, new, 1))

    def test_decoded_value_and_format_are_separate(self):
        for old, new in (("2.6900E-04", "2.6900D-04"), ("100.00", " 100.0"), ("148.31", "148.31 ")):
            changed = ROWS.splitlines()[0].replace(old, new)
            self.assertFalse(ground.formats_match("ground_wave", changed))
            if len(changed) == 102:
                self.assertEqual(read(SINGLE), read(SINGLE.replace(old, new, 1)))
        with self.assertRaises(ValueError):
            ground.formats_match("RP", ROWS.splitlines()[0])

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs the native replay")
    def test_archived_test299(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for path in (
            "surfaces/runs/test299/nec/nec.stdout",
            "public/nec2dx/dx/test299/case.out",
            "public/nec2d/free/test299/case.out",
            "public/nec81/sun4/test299/case.out",
        ):
            with self.subTest(path=path):
                text = (root / path).read_text("ascii")
                (table,) = waves(text)
                self.assertEqual(table.identity, (1, 4, "RP", 0.54, "ground_wave"))
                theta = (1.2348e-9, -17.06) if "sun4" in path else (1.2840e-9, -17.01)
                self.assertEqual(table.rows, ((1000, 0, 1.5, *theta, 0, 0, 0, 0),))

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs the native replay")
    def test_guide03_ground_wave_section_only(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for path in (
            "printed-guide/runs/nec/guide01-04/nec.stdout",
            "public/nec2dx/dx/guide01-04/case.out",
        ):
            with self.subTest(path=path):
                lines = (root / path).read_text("ascii").splitlines()
                title = "RADIATED FIELDS NEAR GROUND"
                i = next(i for i, line in enumerate(lines) if title in line)
                (table,), end = ground._section(lines, i + 1, title, list(lines), (3, 8, "RP", 30))
                self.assertEqual(
                    [r[:3] for r in table.rows], [(100000, 0, z) for z in range(1, 20, 2)]
                )
                self.assertTrue(
                    all(ground.formats_match("ground_wave", row) for row in lines[end - 10 : end])
                )
