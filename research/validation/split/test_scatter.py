"""The independent quantities in the volume and surface controls must stay independent."""

from contextlib import redirect_stdout
from io import StringIO
import unittest

from .scatter_check import HERE, check_row, lossless, read, relative, samples


class SplitCube(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = read(HERE / "scatter.csv", {"method", "polarization"})

    def test_each_level_and_polarization_once(self):
        samples(self.rows)
        for bad in [self.rows[:-1], self.rows * 2, [self.rows[1], *self.rows[1:]]]:
            with self.assertRaises(ValueError):
                samples(bad)

    def test_field_power_and_residual(self):
        row = self.rows[0]
        for field, value, reason in [
            ("residual", 0.01, "residual"),
            ("extinction_W", float("inf"), "power"),
            ("scattered8_W", 0, "angular"),
            ("heat_W", row["heat_W"] / 2, "balance"),
            ("f3_z_im", float("nan"), "nonfinite"),
            ("f0_x_re", 0.5, "longitudinal"),
            ("f2_x_im", -row["f2_x_im"], "forward"),
        ]:
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, reason):
                check_row({**row, field: value})

    def test_relative_norm_detects_a_common_phase_error_despite_nulls(self):
        sample = dict(extinction_W=2, scattered_W=1, heat_W=1, fields=(1j, 0, 0))
        other = dict(sample, fields=(-1j, 0, 0))
        self.assertEqual(relative(other, sample), (0, 0, 0, 2))

    def test_lossless_control(self):
        rows = read(HERE / "leakage.csv", {"polarization"})
        control = read(HERE / "leakage-gauss.csv", {"polarization"})
        with redirect_stdout(StringIO()):
            lossless(rows, control)
            for bad, gauss in (
                (rows, rows[:2]),
                (rows, control[::-1]),
                ([*rows[:-1], dict(rows[-1], high14_W=-1e-9)], control),
                ([*rows[:-1], dict(rows[-1], low10_W=0.0, low14_W=0.0)], control),
            ):
                with self.assertRaises(ValueError):
                    lossless(bad, gauss)


if __name__ == "__main__":
    unittest.main()
