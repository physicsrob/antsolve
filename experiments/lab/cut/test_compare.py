"""Controls for the proposed fixed-fixture comparison."""

import io
import unittest
from contextlib import redirect_stdout
from math import pi, sin
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from .compare import FREQUENCIES, TIP, measurements, predicted, ratio


class FixedFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with redirect_stdout(io.StringIO()):
            cls.z = predicted()

    def test_common_one_port(self):
        rng = Random(12)
        for f in FREQUENCIES:
            for _ in range(15):
                a, b, c = [
                    complex(rng.uniform(0.01, 0.25), rng.uniform(0.02, 0.4)) for _ in range(3)
                ]
                transformed = {k: a + b * v / (1 - c * v) for k, v in self.z.items()}
                for tip in (4, 32):
                    h = ratio(transformed, f, tip, 0)[0]
                    self.assertLess(abs(h - ratio(self.z, f, tip, 0)[0]), 1e-12)
                transformed[f, 4] += 0.01j
                self.assertGreater(
                    abs(ratio(transformed, f, 4, 0)[0] - ratio(self.z, f, 4, 0)[0]), 0.01
                )

    def test_tolerance_and_controls(self):
        rng = Random(7)
        for f in FREQUENCIES:
            for tip in (4, 32):
                h, bound = ratio(self.z, f, tip, 0.001)
                for _ in range(100):
                    noisy = {
                        k: v + 0.0007 * complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
                        for k, v in self.z.items()
                    }
                    self.assertLess(abs(ratio(noisy, f, tip, 0)[0] - h), bound)
                linear = {(f, t): t for t in TIP}
                cosine = {(f, t): t + 101.6 / pi * sin(pi * t / 101.6) for t in TIP}
                for control in (linear, cosine):
                    self.assertGreater(abs(h - ratio(control, f, tip, 0)[0]), bound)
                with self.assertRaises(ValueError):
                    ratio(self.z, f, tip, 0.9)

    def test_readings(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / "new.csv"
            data = "MHz,tip_mm,s11_re,s11_im\n" + "".join(
                f"{f},{t},{z.real},{z.imag}\n" for (f, t), z in self.z.items()
            )
            p.write_text(data)
            self.assertEqual(measurements(p), self.z)
            for bad in (
                data + "600,0,.1,.2\n",
                data + "650,0,0,0\n635,4,.1,.1\n",
                data.replace("600,0,", "601,0,"),
                data.replace("600,0,", "600,0,nan,"),
            ):
                p.write_text(bad)
                with self.assertRaises(ValueError):
                    measurements(p)
