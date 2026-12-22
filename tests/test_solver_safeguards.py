"""Check conductor warnings and corner classification at geometric boundaries."""

import math
import unittest
import warnings

import antsolve
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.solvers.accuracy import _close_parallel
from antsolve.solvers.problem import Wires


def facing(one, other):
    def card(i, endpoints):
        coords = " ".join(str(x) for p in endpoints for x in p)
        return f"GW {i} 11 {coords} .001\n"

    data = "CE\n" + card(1, one) + card(2, other) + "GE\nFR 0 1 0 0 300\nEX 0 1 6 0 1\nXQ\nEN\n"
    (event,) = antsolve.parse_program(data).executions
    return _close_parallel(Wires.from_model(event.model))


class Safeguards(unittest.TestCase):
    def test_tilt_warning_only_on_default(self):
        data = """CE
GW 1 11 -.25 0 0 .25 0 0 .001
GW 2 11 -.25 .004 0 .25 .0040008 0 .001
GE
FR 0 1 0 0 300
EX 0 1 6 0 1
XQ
EN
"""
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "spans 1 and 2"):
            antsolve.simulate(data)
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            antsolve.compat.simulate(data)

    def test_projected_overlap_only_in_both_orders(self):
        # Only the first 10 cm of the tilted wire faces the other wire.
        # On that run the separation ranges from 4 mm to about 6 mm.
        one = ((0, 0, 0), (0, 0, 0.5))
        other = ((0, 0.004, 0.4), (0, 0.014, 0.9))
        for a in (one, one[::-1]):
            for b in (other, other[::-1]):
                self.assertEqual(facing(a, b), (1, 2))
                self.assertEqual(facing(b, a), (1, 2))

    def test_exclude_linked_or_nonfacing_runs(self):
        one = ((0, 0, 0), (0, 0, 0.5))
        for other in (
            ((0, 0, 0), (0, 0.007, 0.5)),  # Common endpoint
            ((0, 0.004, 0.5), (0, 0.004, 1)),  # No overlap
            ((0, 0.004, 0.5), (0, 0.0039992, 1)),  # Overlap on one projection only
            ((0, 0.008, 0), (0, 0.008, 0.5)),  # At the warning threshold
            ((0, 0.004, 0), (0, 0.010, 0.5)),  # Midpoints close, far end clear
            ((-0.1, 0.004, 0.25), (0.1, 0.004, 0.25)),  # Perpendicular
        ):
            with self.subTest(other=other):
                self.assertIsNone(facing(one, other))
                self.assertIsNone(facing(other, one))

    def test_corner_tie_survives_translation(self):
        def corners(offset, turn):
            h = 0.24 * math.cos(math.radians(turn))
            z = -0.24 * math.sin(math.radians(turn))
            a, b = Point(offset - 0.01, 0, 0), Point(offset + 0.01, 0, 0)
            arms = {
                "left": wire(Point(offset - 0.01 - h, 0, z), a, radius=0.001),
                "right": wire(b, Point(offset + 0.01 + h, 0, z), radius=0.001),
            }
            return mesh_for(arms, Voltage(a, b), max_length_m=0.024).corner_joints

        for x in (0.0, 1.0, -1.0, 10.0):
            with self.subTest(offset=x):
                self.assertEqual(corners(x, 44.999999), ())
                self.assertEqual(corners(x, 45), (1, 2))
                self.assertEqual(corners(x, 45.000001), (1, 2))
