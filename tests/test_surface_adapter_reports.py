"""Exercise the differential reader with a short, independent listing.

Two patch and current rows come from NEC2DX on udel-patch07. The count, control
sequence and surrounding sections are reduced for reader tests.
"""

import unittest

from compatibility.surface_reports import formats_match, read_report

GEOMETRY = """   TOTAL PATCHES USED=    2      NO. PATCHES IN A SYMMETRIC CELL=    2

                                            - - - SURFACE PATCH DATA - - -

                                                 COORDINATES IN METERS

 PATCH     COORD. OF PATCH CENTER       UNIT NORMAL VECTOR      PATCH            COMPONENTS OF UNIT TANGENT VECTORS
  NO.      X         Y         Z         X       Y       Z       AREA       X1      Y1      Z1       X2      Y2      Z2
    1   0.20000  -0.07500   0.15000   0.0000 -1.0000  0.0000   0.02250   1.0000  0.0000  0.0000  -0.0000  0.0000  1.0000
    2   0.20000   0.07500   0.15000   0.0000  1.0000  0.0000   0.02250   0.0000  0.0000  1.0000   1.0000  0.0000  0.0000

"""

SOLUTION = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 2.9979E+02 MHZ
                                    WAVELENGTH= 1.0000E+00 METERS

                                          - - - ANTENNA INPUT PARAMETERS - - -

   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER
   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)
     1     1 1.00000E+00 0.00000E+00 1.60098E-02-8.18379E-03 4.95218E+01 2.53142E+01 1.60098E-02-8.18379E-03 8.00490E-03

                                         - - - - SURFACE PATCH CURRENTS - - - -

                                                  DISTANCE IN WAVELENGTHS
                                                  CURRENT IN AMPS/METER

                            - - SURFACE COMPONENTS - -                   - - - RECTANGULAR COMPONENTS - - -
      PATCH CENTER      TANGENT VECTOR 1   TANGENT VECTOR 2           X                   Y                   Z
     X      Y      Z     MAG.       PHASE   MAG.       PHASE    REAL      IMAG.     REAL      IMAG.     REAL      IMAG.
    1
   0.200 -0.075  0.150 3.1255E-03 -109.04 7.5109E-03   90.62 -1.02E-03 -2.95E-03  0.00E+00  0.00E+00 -8.15E-05  7.51E-03
    2
   0.200  0.075  0.150 7.5109E-03   90.62 3.1255E-03 -109.04 -1.02E-03 -2.95E-03  0.00E+00  0.00E+00 -8.15E-05  7.51E-03

"""


def echo(i, code):
    return f" ***** DATA CARD NO.{i:3d}   {code}   0     0     0     0" + "  0.00000E+00" * 6 + "\n"


REPORT = GEOMETRY + echo(1, "XQ") + SOLUTION + echo(2, "EN") + " RUN TIME =     0.001\n"


class SurfaceReaderTests(unittest.TestCase):
    def test_identities_columns_and_layout(self):
        report = read_report(REPORT.replace("\n", "\r\n"))
        data, _, _, current = report.tables
        self.assertEqual(data.identity, (1, 0, "GE", 0.0, "patch"))
        self.assertEqual(current.identity, (1, 1, "XQ", 299.79, "patch_current"))
        self.assertEqual(data.rows[0], (1, 0.2, -0.075, 0.15, 0, -1, 0, 0.0225, 1, 0, 0, 0, 0, 1))
        self.assertEqual(
            current.rows[0],
            (
                1,
                0.2,
                -0.075,
                0.15,
                0.0031255,
                -109.04,
                0.0075109,
                90.62,
                -0.00102,
                -0.00295,
                0,
                0,
                -0.0000815,
                0.00751,
            ),
        )
        self.assertEqual(report.layout.count(("patch_id", 5)), 2)
        for kind in ("patch", "patch_current"):
            self.assertEqual(report.layout.count((kind, 120)), 2)
            i = report.layout.index((kind, 120))
            self.assertTrue(formats_match(kind, REPORT.splitlines()[i]))
        self.assertEqual(REPORT.splitlines()[0], report.layout[0])
        self.assertIn("CURRENT IN AMPS/METER", current.labels[2])

    def test_only_precision_changed(self):
        first = read_report(REPORT)
        for kind, old, new in (
            ("patch", "0.20000", " 0.2000"),
            ("patch_current", "7.51E-03", "7.51D-03"),
        ):
            with self.subTest(kind=kind):
                altered = REPORT.replace(old, new, 1)
                self.assertEqual(first, read_report(altered))
                i = first.layout.index((kind, 120))
                self.assertFalse(formats_match(kind, altered.splitlines()[i]))

    def test_multi_frequency_and_decoy_comments(self):
        comments = (
            " " * 37 + "- - - - COMMENTS - - - -\n"
            " - - - SURFACE PATCH DATA - - -\n"
            " - - - - SURFACE PATCH CURRENTS - - - -\n"
            + " " * 33
            + "- - - STRUCTURE SPECIFICATION - - -\n"
        )
        text = REPORT.replace(SOLUTION, SOLUTION + SOLUTION.replace("2.9979E+02", "3.0010E+02"))
        result = read_report(comments + text)
        self.assertEqual(
            [t.frequency_mhz for t in result.tables if t.kind == "patch_current"],
            [299.79, 300.10],
        )

    def test_new_job_resets_profile_and_patch_ids(self):
        segment = (
            " - - - - SEGMENTATION DATA - - - -\n"
            " COORDINATES IN METERS\n"
            "     1  -0.30000   0.00000   0.01136   0.02273   90.00000   0.00000   0.00200     1    1    2      1\n\n"
        )
        second = REPORT.replace("\n\n", "\n\n" + segment, 1)
        joined = GEOMETRY + echo(1, "XQ") + SOLUTION + echo(2, "NX") + second
        report = read_report(joined)
        self.assertEqual([t.job for t in report.tables if t.kind == "patch"], [1, 2])
        self.assertEqual([t.job for t in report.tables if t.kind == "patch_current"], [1, 2])

    def test_malformed_surfaces(self):
        for old, new in (
            ("TOTAL PATCHES USED=    2", "TOTAL PATCHES USED=    4"),
            ("- - - SURFACE PATCH DATA - - -", "missing"),
            ("- - - - SURFACE PATCH CURRENTS - - - -", "missing"),
            ("CURRENT IN AMPS/METER", "CURRENT IN AMPS"),
            ("TANGENT VECTOR 2", "TANGENT VECTOR 3"),
            ("UNIT NORMAL VECTOR", "UNIT VECTOR"),
            ("0.02250", "*******"),
            ("-109.04", "    NaN"),
            ("3.1255E-03", "3.1255E-0"),
            ("    2   0.20000", "    3   0.20000"),
            ("\n    2\n", "\n    1\n"),
            ("\n    2\n", "\n"),
            ("    1\n", "    1 \n"),
            (GEOMETRY, ""),
        ):
            with self.subTest(bad=old), self.assertRaises(ValueError):
                read_report(REPORT.replace(old, new, 1))
