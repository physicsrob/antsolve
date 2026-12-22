"""The evidence checks run without the surface solver."""

import unittest

from .check import ARCHIVE, _check, compare, read


class Evidence(unittest.TestCase):
    def setUp(self):
        _, self.rows = read(ARCHIVE[:1], nominal=True)
        self.port = self.rows["square", 74]

    def test_matched_controls(self):
        measured, values = read(ARCHIVE)
        self.assertEqual(len(measured), 12)
        for h in measured:
            square = values["coarse", h]
            disk = values["coarse_disk", h]
            self.assertEqual(square["unknowns"], disk["unknowns"])
            self.assertEqual(square["span_mm"], disk["span_mm"])
        with self.assertRaisesRegex(ValueError, "missing calculations"):
            read(ARCHIVE[:1])

    def test_numerical_failures(self):
        for name, value in (
            ("image_X_ohm", "nan"),
            ("image_R_ohm", "0"),
            ("below", "1.1"),
            ("residual", "2e-7"),
            ("balance", "0.01"),
            ("reciprocity", "0.001"),
            ("unknowns", "1"),
            ("span_mm", "0.01"),
            ("MHz", "888.0"),
        ):
            with self.subTest(name=name), self.assertRaises(ValueError):
                _check(self.port | {name: value}, 886.73)

    def test_convention(self):
        # A second doubling can preserve both passivity and the power flags.
        extra = self.port | {"image_R_ohm": str(2 * float(self.port["image_R_ohm"]))}
        with self.assertRaisesRegex(ValueError, "changed image"):
            compare(self.rows, self.rows | {("square", 74): extra})


if __name__ == "__main__":
    unittest.main()
