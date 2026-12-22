"""Live small-model checks and audits of the recorded refinement series."""

import csv
from pathlib import Path
import unittest

import numpy as np

from experiments.galerkin import reference as tube

from .check_fields import cartesian, errors
from .reference import CENTER_M, SIDE_M, Cylinder, Dipole
from .rim import axial_change
from .study import displaced_slopes


def read_table(name):
    with Path(__file__).with_name(name).open() as source:
        return list(csv.DictReader(source))


def slopes(row):
    return np.array(
        [
            complex(float(row[key + "_real"]), float(row[key + "_imag"]))
            for key in ("S_ohm", "Tx_ohm_m", "Tz_ohm_m")
            if key + "_real" in row
        ]
    )


class CheckProjection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = Cylinder(48)

    def test_current_and_power_normalization(self):
        # For the fixed cylinder geometry. radiation() knows that radius.
        m = self.model
        np.testing.assert_allclose(tube.excitation(len(m.c)) @ m.c, 1, atol=1e-12)
        _, _, radiated = tube.radiation(m.kappa, m.c)
        np.testing.assert_allclose(radiated, m.impedance.real / 2, rtol=1e-10)

    def test_spatial_dyadic(self):
        self.assertLess(errors(self.model).max(), 1e-7)

    def test_cartesian_dyadic_volume(self):
        cart = cartesian(self.model, order=10, spatial=True)
        np.testing.assert_allclose(self.model.slopes(), cart, rtol=1e-5)

    def test_units_and_reflection(self):
        d = Dipole()
        twice = Dipole(2 * d.half_length_m, 2 * d.radius_m, 2 * d.drive_width_m, d.frequency_hz / 2)
        transformed = Cylinder(48, twice)
        center = np.array(CENTER_M) * [-2, 2, -2]
        y = transformed.slopes(center, 2 * SIDE_M)
        np.testing.assert_allclose(self.model.slopes(), np.array(y) * [1, -2, -2], rtol=1e-10)

    def test_translation(self):
        np.testing.assert_allclose(
            self.model.slopes(), displaced_slopes(self.model, 0.0625, 12), rtol=4e-6
        )

    def test_rim_displacement(self):
        delta = 0.125 / 1000
        plus, minus = (
            self.model.slopes((-0.042, 0.025, 0.210 + shift), order=16)[0]
            for shift in (delta, -delta)
        )
        slabs = axial_change(self.model, 1, 16, step_mm=0.125)
        np.testing.assert_allclose((plus - minus) / (2 * delta), slabs, rtol=1e-7)

    def test_default_replay(self):
        from .wire import BareWire

        wire = BareWire(10, 1)
        self.assertEqual(wire.state.mesh.segment_count, 21)
        archive = read_table("bare.csv")
        row = next(r for r in archive if r["method"] == "default" and r["gap_mm"] == "34")
        np.testing.assert_allclose(wire.slopes(), slopes(row), rtol=1e-7)
        projected = axial_change(wire, 1, 16, ring_samples=32)
        row = next(r for r in read_table("rim.csv") if r["method"] == "default_ring")
        np.testing.assert_allclose(projected, slopes(row), rtol=1e-7)


class CheckEvidence(unittest.TestCase):
    def test_reference_resolution(self):
        data = read_table("bare.csv")
        for gap, z in [("34", "155"), ("1", "210")]:
            lookup = {
                (r["method"], r["modes_or_cuts"]): slopes(r)
                for r in data
                if r["gap_mm"] == gap and r["center_z_mm"] == z
            }
            target = lookup["tube", "1024"]
            variation = abs(lookup["tube", "512"] - target)
            for probe in ("operator_8192", "cubature", "tail_28", "spectral_20"):
                variation += abs(lookup[probe, "1024"] - target)
            self.assertTrue(np.all(variation < 2e-6 * abs(target)))
            if gap == "34":
                np.testing.assert_allclose(lookup["default", "84"], target, rtol=1e-4)
                np.testing.assert_allclose(lookup["cartesian", "1024"], target, rtol=1e-7)
                np.testing.assert_allclose(lookup["fd_0.03125_mm", "1024"], target, rtol=1e-6)

    def test_rim_effect(self):
        data = read_table("rim.csv")
        values = {
            (r["method"], r["modes_or_cuts"], r["azimuth_count"]): slopes(r)[0]
            for r in data
            if r["gap_mm"] == "1" and r["order"] == "16"
        }
        target = values["tube", "1024", "0"]
        self.assertGreater(abs(values["axis_emitter", "1024", "0"] / target - 1), 0.06)
        self.assertLess(abs(values["default_ring", "168", "32"] / target - 1), 0.0005)
        self.assertLess(
            abs(values["default_ring", "84", "32"] / values["default_ring", "84", "64"] - 1), 1e-9
        )

    def test_published_geometry_symmetry(self):
        data = read_table("ilic.csv")
        self.assertEqual(len(data), 12)
        for row in data:
            self.assertLess(abs(slopes(row)[2]), 1e-9)
        for i in range(0, 12, 3):
            coarse, fine, check = map(slopes, data[i : i + 3])
            np.testing.assert_allclose(coarse, fine, rtol=4e-4)
            np.testing.assert_allclose(fine, check, rtol=1e-7)
