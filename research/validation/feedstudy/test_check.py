"""Network constraints and the recorded forward calculations. No solver needed."""

from cmath import exp
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from math import sqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from . import check
from .distance import bounds, can_delay, distance, required


class FixtureTests(TestCase):
    def test_invariant_under_mismatch_and_delay(self):
        a, b = 41 + 12j, 19 + 8j
        x = distance(a, b)
        self.assertAlmostEqual(distance(a + 7j, b + 7j), x)
        self.assertAlmostEqual(distance(400 / a, 400 / b), x)
        self.assertLess(distance(a + 1, b + 1), x)

        def rotated(y):
            r = (20 - y) / (20 + y) * exp(1.7j)
            return 20 * (1 - r) / (1 + r)

        self.assertAlmostEqual(distance(rotated(a), rotated(b)), x)
        self.assertTrue(can_delay(a, rotated(a), 0.05))
        self.assertFalse(can_delay(a, 20, 0.05))
        self.assertAlmostEqual(required(lambda t: can_delay(22 + 1j, 20, t), 22), 2.0)
        self.assertEqual(required(lambda t: can_delay(20, 20, t), 20), 0.0)
        self.assertIsNone(required(lambda t: False, 1.0))
        with self.assertRaises(ValueError):
            bounds(a, b, 19)
        with self.assertRaises(ValueError):
            distance(a, complex(float("nan"), 0))

    def test_exact_edges(self):
        a, b = 3 + 7j, 4 + 2j
        lo, hi = bounds(a, b, 2.0)
        # Minimum on one edge with dB=1 and unequal conductances.
        self.assertAlmostEqual(lo, distance(5 + 1j, sqrt(26)))
        for da, db in product((i + 1j * j for i in range(-2, 3) for j in range(-2, 3)), repeat=2):
            self.assertTrue(lo - 1e-14 <= distance(a + da, b + db) <= hi + 1e-14)
        self.assertEqual(bounds(4 + 5j, b, 2.0)[0], 0.0)
        self.assertAlmostEqual(bounds(a, b, 0.0)[0], distance(a, b))

    def test_reciprocal_units(self):
        y, z = 44.5, 41.61 + 12.18j
        dy, dz, dg = check.errors(y, z)
        self.assertAlmostEqual(dy, 1000 * dz / (abs(1000 / y) * abs(1000 / z)))
        self.assertAlmostEqual(dg, 40 * dy / (abs(20 + y) * abs(20 + z)))

    def test_readings(self):
        burke, molina = check.readings(check.HERE)
        self.assertEqual(burke["center", 1100] - molina["center", 1100], 0.5 + 7j)
        self.assertEqual(burke["center", 1200], 25 - 15.5j)
        self.assertEqual(molina["corner", 1300], 12 - 5j)

    def test_replay(self):
        with redirect_stdout(StringIO()):
            pred = check.compare(check.HERE)
            check.controls(check.HERE, pred)
            york = check.york(check.HERE)
        self.assertAlmostEqual(pred["center", 1140].imag, 12.17575, places=4)
        self.assertAlmostEqual(pred["corner", 1140].real, 19.23922, places=4)
        self.assertEqual(len(york), 8)

    def test_corrupt_replay(self):
        with TemporaryDirectory() as d:
            target = Path(d) / "sweep.csv"
            lines = (check.HERE / "sweep.csv").read_text().splitlines()
            for bad in (lines[1:-1], lines[1:] + lines[2:3], ["nan" + lines[1][6:], *lines[2:]]):
                target.write_text("\n".join([lines[0], *bad]) + "\n")
                with self.assertRaises(ValueError):
                    check.read_sweep(Path(d))
            fields = lines[0].split(",")
            for k, v in (
                ("fit", "nan"),
                ("G_mS", "-1"),
                ("line", "0.1"),
                ("balance", "0.3"),
                ("window_mS", "0.5"),
            ):
                row = lines[1].split(",")
                row[fields.index(k)] = v
                target.write_text("\n".join([lines[0], ",".join(row), *lines[2:]]) + "\n")
                with self.assertRaises(ValueError):
                    check.read_sweep(Path(d))
