"""Stored-data regressions that would fail with common but misleading reductions."""

import csv
import json
import unittest

from . import (
    check_blocks as blocks,
    check_narrow as narrow,
    check_pairs as pairs,
    check_site as site,
)
from .metrics import difference_pct


class Evidence(unittest.TestCase):
    def test_scaling_and_complex_phase(self):
        self.assertEqual(difference_pct(1, -1, 4, 0.1), 50)
        self.assertEqual(difference_pct((3j, 4), (0, 0), (0, 0), 10), 50)
        for x, y, ref in ((0, 0, (0, 0)), (0, 0, float("inf")), (0, float("nan"), 0)):
            with self.assertRaises(ValueError):
                difference_pct(x, y, ref, 1)

    def test_cross_terms_and_body_heats(self):
        data = json.loads((pairs.HERE / "copper-fine.json").read_text())
        drives = pairs.records("copper")["fine"]
        balance, incoherent = pairs.forms(data, drives)
        self.assertLess(balance, 1e-3)
        self.assertGreater(incoherent, 1)
        # The diagonal powers are unchanged under this omission.
        for key in ("R", "R_low"):
            data[key][0][1] = data[key][1][0] = [0, 0]
        with self.assertRaisesRegex(ValueError, "interference"):
            pairs.forms(data, drives)

    def test_current_and_heat_order(self):
        data = json.loads((pairs.HERE / "copper-fine.json").read_text())
        drives = pairs.records("copper")["fine"]
        mixed = drives["mixed"]
        mixed["heat1_w"] *= 1.5
        with self.assertRaisesRegex(ValueError, "conductor heating"):
            pairs.forms(data, drives)
        mixed["I2"] *= -1
        with self.assertRaisesRegex(ValueError, "terminal currents"):
            pairs.forms(data, drives)

    def test_feeder_signs_and_loads(self):
        row = site.rows("copper", "fine")[0]
        site.validate(row, "fine", "copper")
        for key in ("Iminus_im", "C_re", "Z0_re", "dR", "wire_w", "support_w", "accepted_w"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                site.validate(row | {key: 0.0}, "fine", "copper")
        with self.assertRaises(ValueError):
            site.validate(row | {"support_m": 1}, "fine", "copper")

    def test_fixed_clearance_and_both_sides(self):
        points = dict(zip(narrow.SIDES, site.read(site.HERE / "crossing-fine.csv"), strict=True))
        narrow.check_points(points)
        narrow.same_bare(points.values())
        with self.assertRaisesRegex(ValueError, "unsupported antenna"):
            narrow.same_bare([points["fine"] | {"Fp0_re": 0}])
        for key, change in (
            ("nearer", {"gap_m": 0.00419}),
            ("fine", {"dR": 1.0}),
            ("farther", {"R": 0.05001}),
            ("fine", {"R": 0.04}),
        ):
            with self.subTest(key=key, change=change), self.assertRaises(ValueError):
                narrow.check_points(points | {key: points[key] | change})

    def test_real_flux_is_per_object(self):
        row = blocks.read("nominal", "fine")
        flux = blocks.read("nominal", "flux24")
        blocks.check_flux(row, flux)
        # Total inward power is unchanged when the probes are exchanged.
        with self.assertRaisesRegex(ValueError, "exterior flux"):
            blocks.check_flux(
                row, flux | {"flux_A_W": flux["flux_B_W"], "flux_B_W": flux["flux_A_W"]}
            )
        with self.assertRaisesRegex(ValueError, "solved state"):
            blocks.check_flux(row, flux | {"AB_Q_im": 0})
        with self.assertRaisesRegex(ValueError, "transparent"):
            blocks.check_flux(row | {"air_B_heat_W": row["heat_B_W"]}, flux)

    def test_reversing_objects_preserves_heat_at_each_location(self):
        row = blocks.read("reserved", "solid8")
        with (blocks.HERE / "reserved-reversed.csv").open(newline="") as f:
            (swapped,) = csv.DictReader(f)
        blocks.reversed_checks(row, swapped)
        for k, altered in (
            ("sequence", "AB"),
            ("AB_Q_re", 0.0),
            ("heat_B_W", row["heat_A_W"]),
            ("flux_A_24_W", 0.0),
            ("flux_B_32_W", float("nan")),
        ):
            with self.subTest(k=k), self.assertRaises(ValueError):
                blocks.reversed_checks(row, swapped | {k: altered})

    def test_interaction_is_not_the_direct_path(self):
        row = blocks.read("nominal", "fine")
        interaction = blocks.volume.metrics(row)["interaction"][0]
        direct = blocks.volume.direct(row)
        self.assertGreater(abs(interaction - direct), 0.01)
        # Omit only propagation between solids. The metal still mediates a change.
        altered = row | {
            "dZ_re": float(row["dZ_re"]) - direct.real,
            "dZ_im": float(row["dZ_im"]) - direct.imag,
        }
        self.assertLess(abs(blocks.volume.direct(altered)), 1e-12)
        self.assertGreater(abs(blocks.volume.metrics(altered)["interaction"][0]), 0.01)
        self.assertGreater(blocks.distances(altered, row, row)["interaction"], 100)
