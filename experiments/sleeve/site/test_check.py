"""Small differences need tests even when the full impedance looks unchanged."""

import csv
from unittest import TestCase

from . import check


class TestSite(TestCase):
    def test_small_but_unresolved_signal(self):
        row = check.read(check.HERE, "fine")
        check.validate("fine", row)
        other = row | {"dZ_im": row["dZ_im"] + 0.01, "Z_im": row["Z_im"] + 0.01}
        check.distance(other, row, "Z")
        with self.assertRaisesRegex(ValueError, "dZ changed"):
            check.distance(other, row, "dZ")
        with self.assertRaisesRegex(ValueError, "inconsistent wall shift"):
            check.validate("fine", row | {"dZ_re": -row["dZ_re"]})

    def test_hidden_heat_and_leg_signs(self):
        row = check.read(check.HERE, "copper")
        check.validate("copper", row)
        with self.assertRaisesRegex(ValueError, "jacket power"):
            check.validate("copper", row | {"jacket_W": 0})
        with self.assertRaisesRegex(ValueError, "common current"):
            check.validate("copper", row | {"farther_re": -row["farther_re"]})
        with self.assertRaisesRegex(ValueError, "power imbalance"):
            check.validate("copper", row | {"sky_W": row["sky_W"] * 0.98})
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            check.validate("copper", row | {"base_feed_W": float("nan")})

    def test_control_disappears_in_air(self):
        row = check.read(check.HERE, "guide")
        with self.assertRaisesRegex(ValueError, "transparent wall"):
            check.validate("guide", row | {"ghost_re": 0.01})
        with self.assertRaisesRegex(ValueError, "wrong size"):
            check.validate("guide", row | {"unknowns": 0})

    def test_two_lengths_and_units(self):
        with (check.HERE / "tolerances-guide.csv").open(newline="") as stream:
            (raw,) = csv.DictReader(stream)
        data = {key: float(value) for key, value in raw.items()}
        row = check.read(check.HERE, "copper_guide")
        check.tolerance("guide", data, row)
        for key, message in (
            ("dX_dwall", "wall derivative"),
            ("coat_im", "coat linear prediction"),
            ("wall_im", "wall linear prediction"),
            ("base_Z_re", "inconsistent base_Z"),
        ):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, message):
                check.tolerance("guide", data | {key: data[key] * 1000}, row)

    def test_signed_contrasts(self):
        def example(base, delta):
            return dict(
                base_Z_re=base.real, base_Z_im=base.imag, dZ_re=delta.real, dZ_im=delta.imag
            )

        bare = example(5000, 3 + 4j)
        coated = example(5002 - 6j, 4 + 3j)
        self.assertEqual(check.contrasts(coated, bare), (2 - 6j, 3 + 4j, 4 + 3j, 1 - 1j))

    def test_fixed_voltage_and_fixed_power(self):
        bare = dict(dZ_re=0, dZ_im=2, wall_W=2, feed_W=8)
        coated = dict(dZ_re=1, dZ_im=0, wall_W=3, feed_W=16)
        self.assertEqual(check.relative_changes(coated, bare, "wall_W"), (-0.5, 0.5, -0.25))
