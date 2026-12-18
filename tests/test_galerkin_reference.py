"""Audit the independent dipole evidence. Regeneration checks need SciPy."""

import csv
from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

CSV = Path(__file__).resolve().parents[1] / "experiments/galerkin/evidence/reference.csv"


def records():
    with CSV.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def observables(row):
    return np.array(
        [
            complex(float(row[real]), float(row[imag]))
            for real, imag in (
                ("r_ohm", "x_ohm"),
                ("e90_real_v", "e90_imag_v"),
                ("e45_real_v", "e45_imag_v"),
            )
        ]
    )


class ReferenceEvidence(unittest.TestCase):
    def test_signed_results_and_power_accounting(self):
        rows = records()
        for row in rows:
            z, e90, _ = observables(row)
            accepted = float(row["accepted_w"])
            self.assertGreater(accepted, 0)
            self.assertAlmostEqual(0.5 * (1 / z).real / accepted, 1, places=11)
            self.assertAlmostEqual(float(row["radiated_w"]) / accepted, 1, places=11)
            gain = 10 * np.log10(2 * np.pi * abs(e90) ** 2 / (376.73 * accepted))
            self.assertAlmostEqual(gain, float(row["gain90_dbi"]), places=11)
        ref = [r for r in rows if r["study"] == "reference"]
        self.assertEqual(
            [int(r["frequency_hz"]) for r in ref],
            [275000000, 285000000, 299792458, 525000000, 550000000, 575000000, 600000000],
        )
        self.assertLess(observables(ref[0])[0].imag, 0)
        self.assertGreater(observables(ref[1])[0].imag, 0)
        self.assertGreater(observables(ref[3])[0].imag, 0)
        self.assertLess(observables(ref[4])[0].imag, 0)
        np.testing.assert_allclose(
            observables(ref[2]),
            [85.01334 + 49.35753j, 0.369569 + 0.547182j, 0.228030 + 0.341115j],
            rtol=2e-6,
        )

    def test_refinements_at_fixed_physics(self):
        rows = records()
        for ref in (r for r in rows if r["study"] == "reference"):
            check = [
                r
                for r in rows
                if r["frequency_hz"] == ref["frequency_hz"]
                and (
                    (r["study"] == "basis" and r["modes"] == "512")
                    or (
                        r["study"] in {"rim", "branch", "panel", "tail"}
                        and r["modes"] == "1024"
                    )
                )
            ]
            self.assertCountEqual(
                [r["study"] for r in check], ["basis", "rim", "branch", "panel", "tail", "tail"]
            )
            for other in check:
                z, broadside, oblique = abs(observables(other) / observables(ref) - 1)
                self.assertLess(z, 0.001)
                self.assertLess(max(broadside, oblique), 0.0001)
                if ref["frequency_hz"] == "299792458":
                    self.assertLess(abs(observables(other)[0] - observables(ref)[0]), 0.02)


@unittest.skipUnless(find_spec("scipy"), "spectral regeneration requires SciPy")
class SpectralChecks(unittest.TestCase):
    def test_recurrence_and_transition_against_direct_bessel(self):
        from experiments.galerkin import reference as s

        q = np.geomspace(1, 16384, 144)
        n = s.orders(1024)
        direct = s.special.jv(n[:, None], q)
        np.testing.assert_allclose(s.odd_bessels(len(n), q), direct, atol=1e-12, rtol=0)

    def test_finite_drive_and_independent_radiation_transform(self):
        from experiments.galerkin import reference as s

        u, w = np.polynomial.legendre.leggauss(48)
        n = s.orders(32)
        averages = np.cos(np.outer(n, np.arcsin(u / 21))) @ (w / 2)
        np.testing.assert_allclose(s.excitation(len(n)), averages, atol=1e-14)
        c = np.exp(1j * n) / n
        k = s.electrical_length(600000000)
        e90, e45, _ = s.radiation(k, c)
        q = k / np.sqrt(2)
        expected = 1j * s.ETA * k / 8 * s.special.j0(k * s.RHO) * c[0]
        self.assertAlmostEqual(e90, expected, places=11)
        expected = 1j * s.ETA / 4 * s.special.j0(q * s.RHO) * ((n * s.special.jv(n, q)) @ c)
        self.assertAlmostEqual(e45, expected, places=11)

    def test_replay_one_level_and_constrained_control(self):
        from experiments.galerkin import reference as s

        k = s.electrical_length(299792458)
        high = s.high_integral(k, 32, s.CUTOFF, s.PANEL_ORDER)
        matrix = s.operator(k, high, s.BRANCH_ORDER)
        np.testing.assert_allclose(matrix, matrix.T, atol=1e-9)
        c, constrained = s.currents(matrix)
        edge = s.orders(len(c)) * (-1) ** np.arange(len(c))
        self.assertGreater(abs(edge @ c), 1e-3)
        self.assertLess(abs(edge @ constrained), 1e-14)
        for label, coeff in (("basis", c), ("rim", constrained)):
            row = s.row(299792458, label, coeff, s.CUTOFF, s.PANEL_ORDER, s.BRANCH_ORDER)
            saved = next(
                r
                for r in records()
                if r["frequency_hz"] == "299792458" and r["modes"] == "32" and r["study"] == label
            )
            np.testing.assert_allclose(observables(row), observables(saved), rtol=1e-9)
