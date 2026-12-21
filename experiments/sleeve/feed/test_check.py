"""Check signed contrasts, air controls and the two-port observations."""

import csv
import tempfile
import unittest
from pathlib import Path

from . import check


class FeedTest(unittest.TestCase):
    def test_width_and_wall_signs(self):
        # Two shifts with equal magnitudes and opposite imaginary parts.
        rows = {
            (width, wall): dict(
                Z_re=z0, Z_im=wall * delta, C_re=0, C_im=0, D_re=1, D_im=0, jacket_W=1, wall_W=wall
            )
            for width, z0, delta in ((40, 4, 2), (20, 6, -2))
            for wall in (0, 1)
        }
        pair = {w: check.observe(rows, w) for w in (40, 20)}
        self.assertEqual(check.width_effect(pair, "Z0"), 2)
        self.assertEqual(check.width_effect(pair, "W"), -4j)
        self.assertEqual(check.spread([1j, 1, -1j]), 2)

    def test_shared_feed_effect_cancels_in_air(self):
        air = {40: dict(J0=2, J1=3, H=0), 20: dict(J0=5, J1=6, H=0.5)}
        self.assertEqual(check.air_error(air, "J1"), 0)
        self.assertEqual(check.air_error(air, "H"), 0.5)
        air[20]["J1"] += 0.25
        self.assertEqual(check.air_error(air, "J1"), 0.25)

    def test_allowance_combines_phase_movement_and_air_error(self):
        values = [4 - 0.5j, 4, 4 + 0.5j]
        self.assertEqual(check.allowance(values, 0.5), 1.5 / 4)
        self.assertGreater(check.allowance([0, 1j], 0), 1 / 3)

    def test_reject_damaged_observations(self):
        check.read(check.HERE, "split")
        with (check.HERE / "split.csv").open(newline="") as f:
            rows = list(csv.DictReader(f))
        with tempfile.TemporaryDirectory() as folder:
            for key, value in (
                ("C_re", 1e-7),
                ("jacket_W", 0),
                ("mean_im", 0),
                ("cross_im", 0),
                ("driven", 3),
                ("sky_W", 1e-6),
                ("Z_im", float("nan")),
            ):
                with self.subTest(key=key):
                    with (Path(folder) / "split.csv").open("w", newline="") as f:
                        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
                        writer.writeheader()
                        writer.writerows([rows[0] | {key: value}, *rows[1:]])
                    with self.assertRaises(ValueError):
                        check.read(Path(folder), "split")
