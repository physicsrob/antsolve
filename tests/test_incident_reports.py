"""Check printed plane waves independently of the candidate backend.

The January 1981 control has a seven-segment dipole and an EX 3 sweep.
Repeat its first current and pattern rows to exercise section order offline.
A second short probe supplies the NE and NH section formats.
"""

import os
from pathlib import Path
import unittest

from compatibility import network_reports, reports
from compatibility.surface_reports import read_report

SEGMENTS = """   TOTAL SEGMENTS USED=    7     NO. SEG. IN A SYMMETRIC CELL=    7     SYMMETRY FLAG=  0

                                 - - - - SEGMENTATION DATA - - - -

                                        COORDINATES IN METERS

                         I+ AND I- INDICATE THE SEGMENTS BEFORE AND AFTER I


  SEG.   COORDINATES OF SEG. CENTER     SEG.     ORIENTATION ANGLES    WIRE    CONNECTION DATA   TAG
  NO.       X         Y         Z       LENGTH     ALPHA     BETA      RADIUS    I-   I    I+    NO.
     1   0.00000   0.00000  -0.17143   0.05714   90.00000   0.00000   0.00100     0    1    2      1
     2   0.00000   0.00000  -0.11429   0.05714   90.00000   0.00000   0.00100     1    2    3      1
     3   0.00000   0.00000  -0.05714   0.05714   90.00000   0.00000   0.00100     2    3    4      1
     4   0.00000   0.00000   0.00000   0.05714   90.00000   0.00000   0.00100     3    4    5      1
     5   0.00000   0.00000   0.05714   0.05714   90.00000   0.00000   0.00100     4    5    6      1
     6   0.00000   0.00000   0.11429   0.05714   90.00000   0.00000   0.00100     5    6    7      1
     7   0.00000   0.00000   0.17143   0.05714   90.00000   0.00000   0.00100     6    7    0      1

"""
CONTROLS = """ ***** DATA CARD NO.  1   FR   0     2     0     0  2.00000E+02  1.00000E+01  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00
 ***** DATA CARD NO.  2   EX   3     2     2     0  1.00000E+01  3.00000E+01  2.00000E+01  5.00000E+00  1.00000E+01  5.00000E-01
 ***** DATA CARD NO.  3   RP   0     1     1     0  3.00000E+01  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00

"""
LOW = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 2.0000E+02 MHZ
                                    WAVELENGTH= 1.4990E+00 METERS

"""
HIGH = """                                 - - - - - - FREQUENCY - - - - - -

                                    FREQUENCY= 2.1000E+02 MHZ
                                    WAVELENGTH= 1.4276E+00 METERS

"""
EXCITATION = """                                        - - - EXCITATION - - -

    PLANE WAVE    THETA=  10.00 DEG,  PHI=  30.00 DEG,  ETA=  20.00 DEG,  TYPE -LEFT  =  AXIAL RATIO= 0.500

"""
CURRENTS = """                             - - - CURRENTS AND LOCATION - - -

                                 DISTANCES IN WAVELENGTHS


  SEG.  TAG    COORD. OF SEG. CENTER     SEG.            - - - CURRENT (AMPS) - - -
  NO.   NO.     X        Y        Z      LENGTH     REAL        IMAG.       MAG.        PHASE
     1    1   0.0000   0.0000  -0.1144  0.03812  -1.1841E-06 -2.1573E-05  2.1605E-05  -93.142
     2    1   0.0000   0.0000  -0.0762  0.03812   4.7829E-07 -5.0814E-05  5.0816E-05  -89.461
     3    1   0.0000   0.0000  -0.0381  0.03812   4.9651E-06 -6.7591E-05  6.7774E-05  -85.799
     4    1   0.0000   0.0000   0.0000  0.03812   9.9752E-06 -7.2637E-05  7.3319E-05  -82.181
     5    1   0.0000   0.0000   0.0381  0.03812   1.3372E-05 -6.6064E-05  6.7404E-05  -78.558
     6    1   0.0000   0.0000   0.0762  0.03812   1.3108E-05 -4.8520E-05  5.0259E-05  -74.882
     7    1   0.0000   0.0000   0.1144  0.03812   6.8564E-06 -2.0112E-05  2.1249E-05  -71.176

"""
PATTERN = """                                                - - - RADIATION PATTERNS - - -

  - - ANGLES - -           - POWER GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -
  THETA     PHI        MAJOR   MINOR   TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE
 DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES
   30.00     0.00     -52.36 -999.99  -52.36    0.00000     0.00  LINEAR    1.13914E-03     7.71    0.00000E+00     0.00

"""
TRAILER = """ ***** DATA CARD NO.  4   EN   0     0     0     0  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00

"""
NEAR = """                                   - - - NEAR MAGNETIC FIELDS - - -

            -  LOCATION  -                     -  HX  -               -  HY  -               -  HZ  -
        X          Y          Z          MAGNITUDE   PHASE      MAGNITUDE   PHASE      MAGNITUDE   PHASE
      METERS     METERS     METERS         AMPS/M   DEGREES       AMPS/M   DEGREES       AMPS/M   DEGREES
      -0.1400    -0.2500     1.0800     3.9151E-04   -77.54    6.0902E-04   -77.54    0.0000E+00     0.00

 ***** DATA CARD NO.  4   NE   0     1     1     1 -1.40000E-01 -2.50000E-01  1.08000E+00  0.00000E+00  0.00000E+00  0.00000E+00

                                   - - - NEAR ELECTRIC FIELDS - - -

            -  LOCATION  -                     -  EX  -               -  EY  -               -  EZ  -
        X          Y          Z          MAGNITUDE   PHASE      MAGNITUDE   PHASE      MAGNITUDE   PHASE
      METERS     METERS     METERS        VOLTS/M   DEGREES      VOLTS/M   DEGREES      VOLTS/M   DEGREES
      -0.1400    -0.2500     1.0800     1.7759E-01  -149.77    1.1417E-01    30.23    1.8598E-01   125.65

 ***** DATA CARD NO.  5   RP   0     2     1  1000  3.00000E+01  1.00000E+01  1.50000E+01  0.00000E+00  0.00000E+00  0.00000E+00

                                                - - - RADIATION PATTERNS - - -

  - - ANGLES - -           - POWER GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -
  THETA     PHI        VERT.   HOR.    TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE
 DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES
   30.00    10.00     -21.21 -999.99  -21.21    0.00000    -0.00  LINEAR    5.48781E-02   116.30    0.00000E+00     0.00
   45.00    10.00     -17.71 -999.99  -17.71    0.00000     0.00  LINEAR    8.21510E-02    78.69    0.00000E+00     0.00

 ***** DATA CARD NO.  6   EN   0     0     0     0  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00  0.00000E+00

"""
TIMING = " RUN TIME =     0.001\n"
ANGLES = ((10, 30), (15, 30), (10, 40), (15, 40))
CUTS = [
    EXCITATION.replace("10.00", f"{theta:.2f}").replace("30.00", f"{phi:.2f}") + CURRENTS + PATTERN
    for theta, phi in ANGLES
]
FIRST = LOW + "".join(CUTS)
SECOND = HIGH + "".join(CUTS)
SWEEP = SEGMENTS + CONTROLS + FIRST + SECOND + TRAILER + TIMING


def near_listing():
    controls = CONTROLS.replace("FR   0     2", "FR   0     1").replace(
        "EX   3     2     2", "EX   3     1     1"
    )
    header = controls.split(" ***** DATA CARD NO.  3")[0]
    nh = " ***** DATA CARD NO.  3   NH   0     1     1     1 -1.40000E-01 -2.50000E-01  1.08000E+00  0.00000E+00  0.00000E+00  0.00000E+00\n"
    return SEGMENTS + header + nh + LOW + EXCITATION + CURRENTS + NEAR + TIMING


def entries(report, kind):
    return [t for t in report.tables if t.kind == kind]


class IncidentReaderTests(unittest.TestCase):
    def test_outer_frequency_then_phi_then_theta(self):
        report = read_report(SWEEP.replace("\n", "\r\n"))
        waves = entries(report, "incident")
        self.assertEqual(report.layout.count(("incident", 107)), 8)
        self.assertEqual(
            [(t.frequency_mhz, *t.rows[0]) for t in waves],
            [(f, theta, phi, 20, 3, 0.5) for f in (200, 210) for theta, phi in ANGLES],
        )
        self.assertEqual(waves[0].identity, (1, 3, "RP", 200, "incident"))
        self.assertEqual([len(t.rows) for t in entries(report, "current")], [7] * 8)
        self.assertEqual([t.rows[0][:2] for t in entries(report, "RP")], [(30.0, 0.0)] * 8)
        self.assertFalse(entries(report, "feed") or entries(report, "power"))
        for reader in (reports, network_reports):
            with self.assertRaises(ValueError):
                reader.read_report(SWEEP)

    def test_multiplicative_frequency_step(self):
        changed = SWEEP.replace("FR   0", "FR   1").replace("1.00000E+01", "1.05000E+00", 1)
        self.assertEqual(
            [t.frequency_mhz for t in entries(read_report(changed), "frequency")], [200, 210]
        )

    def test_incidence_validation(self):
        for old, new in (
            ("LEFT  =", "RIGHT ="),
            ("LEFT  =", "left  ="),
            ("10.00 DEG", "10.01 DEG"),
            ("40.00 DEG", "40.01 DEG"),
            ("20.00 DEG", "20.01 DEG"),
            ("10.00 DEG", " 10.0 DEG"),
            (" 0.500", " 0.501"),
            (" 0.500", " 1.500"),
            (" PLANE WAVE", " PLANEWAVE "),
            (" - - - EXCITATION - - -", ""),
            ("EX   3", "EX   1"),
        ):
            with self.subTest(old=old, new=new), self.assertRaises(ValueError):
                read_report(SWEEP.replace(old, new, 1))

    def test_missing_extra_and_reordered_sections(self):
        for old, new in (
            (SECOND, ""),
            (FIRST + SECOND, SECOND + FIRST),
            (HIGH, LOW),
            (HIGH, ""),
            ("2.1000E+02 MHZ", "2.1100E+02 MHZ"),
            ("FR   0     2", "FR   0     1"),
            ("EX   3     2", "EX   3     3"),
            (CUTS[0] + CUTS[1], CUTS[1] + CUTS[0]),
            (CUTS[3], ""),
            (CUTS[0], CUTS[0] * 2),
            (EXCITATION, ""),
            (CURRENTS, ""),
            (CURRENTS.splitlines()[-2], ""),
            ("     2    1   0.0000", "     3    1   0.0000"),
            ("TOTAL SEGMENTS USED=    7", "TOTAL SEGMENTS USED=    6"),
            (PATTERN, ""),
            ("30.00     0.00", "29.00     0.00"),
            (TIMING, ""),
        ):
            with self.subTest(old=old[:50], new=new[:50]), self.assertRaises(ValueError):
                read_report(SWEEP.replace(old, new, 1))

    def test_single_angle_field_reuse(self):
        text = near_listing()
        report = read_report(text)
        self.assertEqual(
            [t.kind for t in report.tables],
            ["segment", "frequency", "incident", "current", "NH", "NE", "RP"],
        )
        self.assertEqual(entries(report, "incident")[0].identity, (1, 3, "NH", 200, "incident"))
        self.assertEqual(entries(report, "NH")[0].rows[0][:4], (-0.14, -0.25, 1.08, 3.9151e-4))
        self.assertEqual(entries(report, "NE")[0].rows[0][:4], (-0.14, -0.25, 1.08, 1.7759e-1))
        for old, new in (
            ("FR   0     1", "FR   0     2"),
            ("EX   3     1", "EX   3     2"),
            ("NH   0     1", "NH   0     2"),
            ("1.0800 ", "1.1800 "),
            ("NE   0     1", "NE   0     2"),
            ("RP   0     2", "RP   0     1"),
        ):
            with self.subTest(old=old), self.assertRaises(ValueError):
                read_report(text.replace(old, new, 1))

    @unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "needs the native replay")
    def test_public_native_incident_profiles(self):
        root = Path(os.environ["ANTSOLVE_STUDY"])
        for name, angles, patches, currents, near, far in (
            ("udel-patch01", [(90, 0, 0, 1, 0)], 54, 0, 81, 703),
            (
                "udel-patch02",
                [(30, 0, 0, 1, 0), (60, 0, 0, 1, 0), (90, 0, 0, 1, 0)],
                24,
                0,
                0,
                2109,
            ),
            ("udel-patch03", [(45, 30, 0, 2, 1)], 17, 0, 0, 703),
            (
                "guide07-08",
                [(0, 0, 0, 1, 0)] + [(45, 0, 0, 1, 0)] * 3 + [(0, 0, 0, 1, 0), (90, 30, -90, 1, 0)],
                0,
                118,
                0,
                44,
            ),
        ):
            dx = root / "public/nec2dx/dx" / name / "case.out"
            fixed = (
                root
                / (
                    "surfaces/runs/" + name + "/nec"
                    if patches
                    else "printed-guide/runs/nec/" + name
                )
                / "nec.stdout"
            )
            for path in (fixed, dx):
                with self.subTest(name=name, layout=path.name):
                    text = path.read_text("ascii")
                    report = read_report(text)
                    self.assertEqual([t.rows[0] for t in entries(report, "incident")], angles)
                    for kind, count in (
                        ("patch_current", patches),
                        ("current", currents),
                        ("NE", near),
                        ("RP", far),
                    ):
                        self.assertEqual(sum(len(t.rows) for t in entries(report, kind)), count)
                    # Preserve the echoed controls but drop the end of one table.
                    lines = text.splitlines()
                    kind = "patch_current" if patches else "current"
                    end = max(
                        i
                        for i, line in enumerate(report.layout)
                        if isinstance(line, tuple) and line[0] == kind
                    )
                    del lines[end - int(bool(patches)) : end + 1]
                    with self.assertRaises(ValueError):
                        read_report("\n".join(lines))
