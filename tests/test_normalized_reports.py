"""Independent normalized RP reading on reduced January 1981 listings."""

import os
from pathlib import Path
import unittest

from compatibility.normalized_reports import formats_match
from compatibility.surface_reports import read_report

CONTROL = """ ***** DATA CARD NO.  1   FR   0     1     0     0  1.49900E+02  1.00000E+01  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  2   EX   0     1     4     0  1.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  3   RP   0     4     2  1501  1.50000E+01  2.50000E+01  1.25000E+01  3.75000E+01  0.00000E+00  0.00000E+00
"""
SOLUTION = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 1.4990E+02 MHZ
                                    WAVELENGTH= 2.0000E+00 METERS

                                          - - - ANTENNA INPUT PARAMETERS - - -

   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER
   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)
     1     4 1.00000E+00 0.00000E+00 2.01243E-03-3.24033E-03 1.38315E+02 2.22709E+02 2.01243E-03-3.24033E-03 1.00621E-03
"""
RP = """                                                - - - RADIATION PATTERNS - - -

  - - ANGLES - -           - POWER GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -
  THETA     PHI        VERT.   HOR.    TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE
 DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES
   15.00    25.00      -9.00  -29.56   -8.96    0.00000     5.35  LINEAR    8.71591E-02   -20.89    8.16859E-03   -20.89
   27.50    25.00     -16.40  -29.98  -16.22    0.00000    11.84  LINEAR    3.71621E-02   -33.59    7.78957E-03   -33.59
   40.00    25.00     -27.43  -30.07  -25.55    0.00000   -36.43  LINEAR    1.04369E-02   127.97    7.70413E-03   -52.03
   52.50    25.00     -12.42  -29.83  -12.35    0.00000    -7.68  LINEAR    5.87519E-02   104.63    7.92238E-03   -75.37
   15.00    62.50     -11.49   -9.75   -7.52    0.00000   -50.69  LINEAR    6.54448E-02   -16.63    7.99290E-02   163.37
   27.50    62.50     -22.86  -10.01   -9.79    0.00000   -77.17  LINEAR    1.76734E-02   -25.99    7.76153E-02   154.01
   40.00    62.50     -18.51   -9.97   -9.40    0.00000    69.49  LINEAR    2.91638E-02   138.54    7.79423E-02   138.54
   52.50    62.50     -10.02   -9.65   -6.82    0.00000    46.22  LINEAR    7.74973E-02   117.70    8.08688E-02   117.70
"""
AVERAGE = """   AVERAGE POWER GAIN= 8.64513E-02       SOLID ANGLE USED IN AVERAGING=( 0.0744)*PI STERADIANS.
"""
TITLE = """                                     - - - - NORMALIZED GAIN - - - -

                                           TOTAL GAIN
                                      NORMALIZATION FACTOR =    -6.82 DB

    - - ANGLES - -      GAIN           - - ANGLES - -      GAIN           - - ANGLES - -      GAIN
    THETA     PHI        DB            THETA     PHI        DB            THETA     PHI        DB
   DEGREES  DEGREES                   DEGREES  DEGREES                   DEGREES  DEGREES
"""
DATA = """     15.00    25.00     -2.14           52.50    25.00     -5.53           40.00    62.50     -2.58
     27.50    25.00     -9.40           15.00    62.50     -0.70           52.50    62.50      0.00
     40.00    25.00    -18.72           27.50    62.50     -2.97
"""
END = """ ***** DATA CARD NO.  4   EN   0     0     0     0  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00

 RUN TIME =     0.001
"""
DIRECTIVE_CONTROL = """ ***** DATA CARD NO.  1   FR   0     1     0     0  1.49900E+02  1.00000E+01  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  2   EX   0     1     4     0  1.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  3   RP   0     2     3  1110  1.50000E+01  2.50000E+01  1.25000E+01  3.75000E+01  0.00000E+00  0.00000E+00
"""
DIRECTIVE_ROWS = """                                                - - - RADIATION PATTERNS - - -

  - - ANGLES - -       - DIRECTIVE GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -
  THETA     PHI        VERT.   HOR.    TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE
 DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES
   15.00    25.00      -9.00  -29.56   -8.96    0.00000     5.35  LINEAR    8.71591E-02   -20.89    8.16859E-03   -20.89
   27.50    25.00     -16.40  -29.98  -16.22    0.00000    11.84  LINEAR    3.71621E-02   -33.59    7.78957E-03   -33.59
   15.00    62.50     -11.49   -9.75   -7.52    0.00000   -50.69  LINEAR    6.54448E-02   -16.63    7.99290E-02   163.37
   27.50    62.50     -22.86  -10.01   -9.79    0.00000   -77.17  LINEAR    1.76734E-02   -25.99    7.76153E-02   154.01
   15.00   100.00     -33.20   -4.70   -4.70    0.00000    87.85  LINEAR    5.37092E-03   166.74    1.42916E-01   166.74
   27.50   100.00     -13.83   -4.57   -4.08    0.00000    70.99  LINEAR    5.00037E-02   160.01    1.45147E-01   160.01


                                     - - - - NORMALIZED GAIN - - - -

                                      MAJOR AXIS GAIN
                                      NORMALIZATION FACTOR =    -4.08 DB

    - - ANGLES - -      GAIN           - - ANGLES - -      GAIN           - - ANGLES - -      GAIN
    THETA     PHI        DB            THETA     PHI        DB            THETA     PHI        DB
   DEGREES  DEGREES                   DEGREES  DEGREES                   DEGREES  DEGREES
     15.00    25.00     -4.88           15.00    62.50     -3.44           15.00   100.00     -0.62
     27.50    25.00    -12.13           27.50    62.50     -5.70           27.50   100.00      0.00
"""
BODY = SOLUTION + "\n" + RP + "\n" + AVERAGE + "\n" + TITLE + DATA
SAMPLE = CONTROL + BODY + "\n" + END
DIRECTIVE = DIRECTIVE_CONTROL + SOLUTION + "\n" + DIRECTIVE_ROWS + "\n" + END


class NormalizedReaderTests(unittest.TestCase):
    def test_columns_read_top_to_bottom_and_left_to_right(self):
        report = read_report(SAMPLE.replace("\n", "\r\n"))
        rp, average, scaling, table = report.tables[-4:]
        self.assertEqual(average.kind, "average")
        self.assertEqual(scaling.identity, (1, 3, "RP", 149.9, "normalization"))
        self.assertEqual(scaling.rows, ((5, -6.82),))
        self.assertEqual(table.identity, (1, 3, "RP", 149.9, "normalized"))
        self.assertEqual([r[:2] for r in table.rows], [r[:2] for r in rp.rows])
        self.assertEqual(
            [r[-1] for r in table.rows], [-2.14, -9.4, -18.72, -5.53, -0.70, -2.97, -2.58, 0.0]
        )
        self.assertEqual(report.layout.count(("normalized", 99)), 2)
        self.assertEqual(report.layout.count(("normalized", 64)), 1)
        self.assertEqual(report.layout.count(("normalization", 72)), 1)
        for i, line in enumerate(report.layout):
            if isinstance(line, tuple) and line[0] in ("normalization", "normalized"):
                self.assertTrue(formats_match(line[0], SAMPLE.splitlines()[i]))

    def test_directive_heading_and_normalization_component_are_independent(self):
        rp, scaling, table = read_report(DIRECTIVE).tables[-3:]
        self.assertIn("DIRECTIVE GAINS", rp.labels[0])
        self.assertIn("VERT.", rp.labels[1])
        self.assertEqual(scaling.rows, ((1, -4.08),))
        self.assertEqual(table.rows[-1], (27.50, 100.0, 0))
        for old, new in (
            ("DIRECTIVE", "POWER"),
            ("VERT.", "MAJOR"),
            ("MAJOR AXIS GAIN", "VERTICAL GAIN"),
            ("1110", "1100"),
            ("1110", "1510"),
        ):
            with self.subTest(old=old, new=new), self.assertRaises(ValueError):
                read_report(DIRECTIVE.replace(old, new))

    def test_directive_without_normalization(self):
        ordinary = DIRECTIVE_ROWS.split(" - - - - NORMALIZED GAIN")[0].rstrip()
        listing = (
            DIRECTIVE_CONTROL.replace("1110", "1010") + SOLUTION + "\n" + ordinary + "\n\n" + END
        )
        self.assertEqual(read_report(listing).tables[-1].kind, "RP")
        with self.assertRaisesRegex(ValueError, "heading"):
            read_report(listing.replace("DIRECTIVE", "POWER"))

    def test_explicit_factor_and_gain_precision(self):
        requested = CONTROL.removesuffix("  0.00000E+00\n") + " -6.82000E+00\n"
        text = SAMPLE.replace(CONTROL, requested)
        self.assertEqual(read_report(text).tables[-2].rows, ((5, -6.82),))
        with self.assertRaises(ValueError):
            read_report(text.replace("-6.82 DB", "-6.81 DB"))
        for kind, old, new in (
            ("normalization", "    -6.82 DB", "   -6.820 DB"),
            ("normalized", "    -2.14", "   -2.140"),
        ):
            with self.subTest(kind=kind):
                changed = SAMPLE.replace(old, new, 1)
                self.assertEqual(read_report(SAMPLE), read_report(changed))
                line = next(row for row in changed.splitlines() if new in row)
                self.assertFalse(formats_match(kind, line))

    def test_sweep_needs_a_grid_and_frequency_header_for_each_solution(self):
        control = CONTROL.replace("FR   0     1", "FR   0     2")
        second = BODY.replace("1.4990E+02 MHZ", "1.5990E+02 MHZ")
        # The final data line can directly precede the next control echo.
        text = control + BODY + "\n" + second + END
        tables = read_report(text).tables
        self.assertEqual(
            [t.frequency_mhz for t in tables if t.kind == "normalized"], [149.9, 159.9]
        )
        with self.assertRaises(ValueError):
            read_report(control + BODY + END)
        with self.assertRaises(ValueError):
            read_report(control + BODY + "\n" + BODY.removeprefix(SOLUTION) + END)

    def test_bad_normalization_and_incomplete_or_extra_rows(self):
        first, middle, last = DATA.splitlines(keepends=True)
        factor = TITLE.splitlines(keepends=True)[3]
        for old, new in (
            ("NORMALIZED GAIN", "OTHER GAIN"),
            ("TOTAL GAIN", "MINOR AXIS GAIN"),
            (factor, ""),
            (factor, factor * 2),
            ("-6.82 DB", "-6.82 W "),
            ("-6.82 DB", "***** DB"),
            (
                "DEGREES  DEGREES                   DEGREES",
                "RADIANS  DEGREES                   DEGREES",
            ),
            (AVERAGE, ""),
            ("1501", "1500"),
            ("1501", "1001"),
            (TITLE + DATA, ""),
            (DATA, ""),
            (first, ""),
            (last, ""),
            (first, first * 2),
            (first + middle, middle + first),
            (last, last + first),
            (last, last + "\n" + first),
            (last, last + "\n" + factor),
            (first, first.replace("52.50", "52.51")),
            (middle, middle.replace("62.50", "63.50")),
            (first, first.replace("-2.14", "  NaN")),
            (first, first[:-2] + "\n"),
            (first, first[:29] + "0" + first[30:]),
        ):
            with self.subTest(old=old[:50], new=new[:50]), self.assertRaises(ValueError):
                read_report(SAMPLE.replace(old, new, 1))

    def test_clipped_ordinary_pattern_is_excluded(self):
        with self.assertRaisesRegex(ValueError, "horizon clipping"):
            read_report(SAMPLE.replace(RP.splitlines(keepends=True)[-1], ""))

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs the native replay")
    def test_guide05_native_builds_and_uncrossed_control(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for path, db in (
            ("printed-guide/runs/nec/guide05/nec.stdout", 9.75),
            ("public/nec2dx/dx/guide05/case.out", 9.75),
            ("printed-guide/runs/nec/guide05-positive/nec.stdout", 9.63),
        ):
            with self.subTest(path=path):
                text = (root / path).read_text("ascii")
                report = read_report(text)
                rp, scaling, table = report.tables[-3:]
                self.assertEqual(table.identity, (1, 14, "RP", 46.29, "normalized"))
                self.assertIn("DIRECTIVE GAINS", rp.labels[0])
                self.assertEqual(scaling.rows, ((1, db),))
                self.assertEqual([r[:2] for r in table.rows], [(t, 0) for t in range(90, -91, -5)])
                self.assertEqual(report.layout.count(("normalized", 99)), 12)
                self.assertEqual(report.layout.count(("normalized", 29)), 1)
