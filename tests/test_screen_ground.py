"""Electrical cross-check of guide 10 with all wires present in one direct solve.

The test compares the archived second-job observables. The saved-matrix
format, control flow and whole listing remain outside this diagnostic.
"""

import math
import os
from pathlib import Path
import unittest

import numpy as np

from compatibility import reports
from compatibility.acceptance.inventory import fixtures
from antsolve.compat import simulate


def explicit_radials():
    # REFLC rotates the previous generation by this rounded angle. Use the
    # same convention for the endpoints to preserve even the +/-180° cut.
    step = 6.283185308 / 6
    c, s = math.cos(step), math.sin(step)
    x, y = 30.0, 0.0
    lines = ["CE Six explicit radials and a monopole above Sommerfeld ground"]
    for _ in range(6):
        lines.append(f"GW 0 12 0. 0. .01 {x:.13f} {y:.13f} .01 .003")
        x, y = x * c - y * s, x * s + y * c
    lines.extend(
        (
            "GW 1 6 0. 0. .01 0. 0. 7.51 .003",
            "GE 1",
            "FR 0 1 0 0 10.",
            "GN 2 0 0 0 4. .001",
            "EX 0 1 1 0 1.",
            "RP 0 19 2 1001 0. 0. 5. 90.",
            "EN",
        )
    )
    return "\n".join(lines) + "\n"


def _table(lines, heading, kind, count=1):
    """Read a single physical table without interpreting the WG or GF jobs."""
    starts = [i for i, line in enumerate(lines) if line.strip() == heading]
    if len(starts) != count:
        raise ValueError(f"unexpected number of {heading} tables")
    _, rows, _, _ = reports._table(lines, starts[-1] + 1, kind, lines.copy())
    return np.asarray(rows)


@unittest.skipUnless(os.environ.get("ANTSOLVE_STUDY"), "requires both archived guide 10 reports")
class ScreenGroundTests(unittest.TestCase):
    def test_explicit_wires_against_saved_screen(self):
        run = simulate(explicit_radials())
        (result,) = run.results
        (port,) = result.solution.ports
        (observation,) = result.observations
        self.assertEqual((port.tag, port.segment, port.voltage), (1, 73, 1.0))
        candidate = reports.read_report(run.listing)
        (geometry,) = [t for t in candidate.tables if t.kind == "segment"]
        self.assertEqual(len(geometry.rows), 78)
        cases = fixtures("public", names=("guide10",))
        self.assertEqual([case.profile for case in cases], ["fixed", "free"])
        for case in cases:
            with self.subTest(profile=case.profile):
                _, text = case.load(Path(os.environ["ANTSOLVE_STUDY"]))
                lines = text.splitlines()
                mhz = [
                    float(line.split("=")[1].split()[0])
                    for line in lines
                    if line.lstrip().startswith("FREQUENCY=")
                ]
                soil = [
                    complex(*map(float, m.groups()))
                    for line in lines
                    if (m := reports.SOIL.fullmatch(line))
                ]
                self.assertEqual(mhz, [10.0, 10.0])
                self.assertEqual(soil, [4 - 1.7976j] * 2)
                native = _table(lines, "- - - - SEGMENTATION DATA - - - -", "segment", 2)
                # Include endpoint connection codes at the seven-way junction.
                ids = [0, 8, 9, 10, 11]
                direct = np.asarray(geometry.rows)
                np.testing.assert_array_equal(direct[:, ids], native[:, ids])
                diff = direct[:, 1:8] - native[:, 1:8]
                diff[:, 4:6] = (diff[:, 4:6] + 180) % 360 - 180
                np.testing.assert_allclose(diff, 0, atol=1e-5 + 1e-12)
                (feed,) = _table(lines, "- - - ANTENNA INPUT PARAMETERS - - -", "feed")
                np.testing.assert_array_equal(feed[:4], [1, 73, 1.0, 0.0])
                z = complex(*feed[6:8])
                self.assertLessEqual(abs(port.impedance - z), max(1e-3, 1.1e-4 * abs(z)))
                currents = _table(lines, "- - - CURRENTS AND LOCATION - - -", "current")
                np.testing.assert_array_equal(currents[:, 0], np.arange(1, 79))
                reference = currents[:, 6] + 1j * currents[:, 7]
                floor = max(1e-12, 1e-6 * abs(reference).max())
                np.testing.assert_array_less(
                    abs(result.solution.currents - reference),
                    np.maximum(floor, 1.1e-4 * abs(reference)),
                )
                rp = _table(lines, "- - - RADIATION PATTERNS - - -", "RP")
                self.assertEqual(rp.shape, (38, 12))
                np.testing.assert_array_equal(observation.points, rp[:, :2])
                fields = rp[:, (8, 10)] * np.exp(1j * np.deg2rad(rp[:, (9, 11)]))
                floor = max(1e-12, 1e-6 * abs(fields).max())
                limits = np.maximum(floor, abs(fields) * (1.1e-4 + math.radians(0.01)))
                # Test both complex components even when the gain is unresolved.
                np.testing.assert_array_less(abs(observation.values - fields), limits)
                p = observation.pattern
                gains = np.column_stack((p.first_db, p.second_db, p.total_db))
                resolved = np.maximum(gains, rp[:, 2:5]) >= rp[:, 4].max() - 60
                np.testing.assert_array_equal(resolved.sum(axis=0), [34, 0, 34])
                np.testing.assert_allclose(gains[resolved], rp[:, 2:5][resolved], atol=0.02, rtol=0)
                visible = resolved[:, 2]
                np.testing.assert_allclose(
                    p.axial_ratio[visible], rp[visible, 5], atol=0.0002, rtol=0
                )
                tilt = (p.tilt_deg[visible] - rp[visible, 6] + 90) % 180 - 90
                np.testing.assert_allclose(tilt, 0, atol=0.02)
                np.testing.assert_array_equal(rp[visible, 7], 2)
                np.testing.assert_array_equal(p.sense[visible], "LINEAR")
                (avg,) = [m for line in lines if (m := reports.AVERAGE.fullmatch(line))]
                self.assertAlmostEqual(p.solid_angle_sr / math.pi, float(avg[2]), places=4)
                self.assertLessEqual(abs(p.average_gain - float(avg[1])), 1.1e-4 * float(avg[1]))
