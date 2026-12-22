"""Network constraints and the recorded forward calculations. No solver needed."""

from cmath import exp
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
from math import sqrt
from pathlib import Path
from statistics import mean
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

    def test_numerical_allowances(self):
        meas = (22.0, 18.0)
        pred = (20.0, 20.0)
        for needed in check.margins(meas, pred):
            self.assertAlmostEqual(needed, 2.0)
        widths = (1.0, 0.5)
        widened = check.margins(meas, pred, widths)
        for needed in widened:
            self.assertTrue(0.0 < needed < 2.0)
        self.assertEqual(check.margins(meas, pred, (2.0, 2.0)), (0.0, 0.0, 0.0))

    def test_possible_zero_resistances(self):
        # A 50-ohm physical line is 100 ohms on the doubled scale.
        for z in (80.0, 125.0, 64.0 - 16j):
            a, b = check.zero_resistances(z)
            self.assertAlmostEqual(a * b, 10000)
            for r in (a, b):
                self.assertAlmostEqual(distance(z / 2, 50), distance(r / 2, 50))

    def test_pin_scale(self):
        self.assertAlmostEqual(check.magnetic_step(1140, 1.6, 2), 1.59, delta=0.01)
        self.assertAlmostEqual(2 * check.magnetic_step(886.73, 3.175, 4), 9.8, delta=0.05)

    def test_readings(self):
        burke, molina = check.readings(check.HERE)
        self.assertEqual(burke["center", 1100] - molina["center", 1100], 0.5 + 7j)
        self.assertEqual(burke["center", 1200], 25 - 15.5j)
        self.assertEqual(molina["corner", 1300], 12 - 5j)

    def test_replay(self):
        with redirect_stdout(StringIO()):
            pred = check.compare(check.HERE)
            controls = check.controls(check.HERE, pred)
            york = check.york(check.HERE)
        meas = {k: v[0] for k, v in check.bond.reference().items()}
        y, z, g = map(mean, zip(*(check.errors(meas[k], pred[k]) for k in meas)))
        self.assertAlmostEqual(y, 4.40949, places=5)
        self.assertAlmostEqual(z, 5.52816, places=5)
        self.assertAlmostEqual(g, 0.07200, places=5)
        for width, counts in ((0.05, (16, 5, 7)), (0.5, (13, 4, 1)), (1.0, (10, 2, 0))):
            delay, lossy, passive = check.tests(meas, pred, width)
            self.assertEqual((len(delay), len(lossy), len(passive)), counts)
            self.assertTrue(set(lossy).issubset(delay))
        self.assertAlmostEqual(pred["center", 1140].imag, 12.17575, places=4)
        self.assertAlmostEqual(pred["corner", 1140].real, 19.23922, places=4)
        self.assertEqual(len(controls), 10)
        pair = [pred[p, 1140] for p in check.PLACES]
        pin = [check.admittance(controls[p, 1140, "step"]) for p in check.PLACES]
        for base, step, expected in zip(
            pair, pin, (0.02176 + 1.58220j, 0.02613 + 1.54639j), strict=True
        ):
            delta = 1000 / step - 1000 / base
            self.assertAlmostEqual(delta, expected, delta=1e-5)
        self.assertAlmostEqual(
            check.margins([meas[p, 1140] for p in check.PLACES], pair)[2], 0.41966, places=5
        )
        self.assertAlmostEqual(
            check.admittance(controls["disk", 1140, "mesh"]).imag, 27.87983, places=5
        )
        self.assertEqual(len(york), 8)
        self.assertAlmostEqual(york[74, "coax"]["X_ohm"], -16.41139, places=5)
        self.assertAlmostEqual(york[74, "disk"]["R_ohm"], 68.97763, places=5)
        self.assertAlmostEqual(york[295, "coax"]["X_ohm"], -3.95167, places=5)
        self.assertAlmostEqual(york[295, "disk"]["R_ohm"], 94.46946, places=5)
        pins = check.records(
            check.HERE / "pins.csv", ("height_mm", "case"), [(74, "pin1"), (74, "pin2")]
        )
        self.assertAlmostEqual(pins[74, "pin1"]["X_ohm"], -7.83154, places=5)
        self.assertAlmostEqual(pins[74, "pin2"]["X_ohm"], 2.92089, places=5)

    def test_corrupt_replay(self):
        with TemporaryDirectory() as d:
            target = Path(d) / "sweep.csv"
            lines = (check.HERE / "sweep.csv").read_text().splitlines()
            target.write_text("\n".join(lines) + "\n")
            self.assertEqual(len(check.read_sweep(Path(d))), 16)
            for bad in (lines[1:-1], lines[1:] + lines[2:3], ["nan" + lines[1][6:], *lines[2:]]):
                target.write_text("\n".join([lines[0], *bad]) + "\n")
                with self.assertRaises(ValueError):
                    check.read_sweep(Path(d))
            fields = lines[0].split(",")
            for k, v in (
                ("fit", "nan"),
                ("G_mS", "-1"),
                ("G_mS", "41.609"),
                ("line", "0.1"),
                ("balance", "0.3"),
                ("exchange_S", "0.002"),
                ("min_G_mS", "-1"),
                ("window_mS", "0.5"),
            ):
                row = lines[1].split(",")
                row[fields.index(k)] = v
                target.write_text("\n".join([lines[0], ",".join(row), *lines[2:]]) + "\n")
                with self.assertRaises(ValueError):
                    check.read_sweep(Path(d))
