"""Check the subtracted signal and the accounting on both sides of the wall comparison."""

import io
import unittest
from contextlib import redirect_stdout

from . import check


class TestReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = check.load(check.HERE / "bare.csv", bare=True)

    def test_signed_change(self):
        value = check.slab.number(self.rows["fine"], "dZ")
        with redirect_stdout(io.StringIO()):
            check.compare(self.rows, "dZ", value)
            for wrong in (-value, value.conjugate(), complex("nan")):
                with self.assertRaises(AssertionError):
                    check.compare(self.rows, "dZ", wrong)

    def test_power_and_subtraction(self):
        row = self.rows["fine"]
        for change in (
            {"air_Z_re": row["wall_Z_re"]},
            {"bare_feed_W": row["feed_W"]},
            {"bare_jacket_W": 1e-9},
            {"heat_W": row["heat_W"] * 0.99},
            {"reaction_error_ohm": 1e-4},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check.validate(row | change, bare=True)

    def test_uncoated_cannot_stand_in_for_coated(self):
        with self.assertRaises(ValueError):
            check.load(check.HERE / "bare.csv", bare=False)

    def test_sampled_and_integrated_copper_work(self):
        from . import check_copper

        rows = check_copper.read(check.HERE / "copper.csv")
        row = rows["copper"]["fine"]
        for change in (
            {"metal_W": row["metal_W"] * 0.99},
            {"bare_work_error": 1e-5},
            {"bare_metal_W": 0},
            {"work_error": -1},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check.validate(row | change, bare=False, copper=True)
        with self.assertRaises(ValueError):
            check.validate(row, bare=False)

    def test_legs(self):
        from . import currents

        row = check.load(check.HERE / "volume.csv", bare=False)["fine"]
        currents.verify(row)
        for change in (
            {"Iminus_im": -row["Iminus_im"]},
            {"D_re": row["C_re"]},
            {"current_z_m": 9},
            {"bare_C_re": 1e-6},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                currents.verify(row | change)

    def test_coated_replay(self):
        from . import currents

        path = check.HERE / "volume.csv"
        row = check.load(path, bare=False)["fine"]
        with redirect_stdout(io.StringIO()):
            check.check(path, surface=check.slab.number(row, "dZ"))
            currents.check(path, common=check.slab.number(row, "C"))
            with self.assertRaises(AssertionError):
                currents.check(path, differential=-check.slab.number(row, "D"))
            for key in ("jacket_W", "bare_jacket_W"):
                with self.subTest(key=key), self.assertRaises(ValueError):
                    check.validate(row | {key: row[key] * 0.5}, bare=False)
