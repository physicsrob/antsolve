"""Check the parallel tube reference and its destructive interference."""

import csv
import unittest
from importlib.util import find_spec
from pathlib import Path

import numpy as np

from tests.fixtures import FIXTURES

ROOT = Path(__file__).resolve().parents[1]
CSV = FIXTURES / "integrals/pair_reference.csv"


def records():
    with CSV.open(encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            label = row.pop("study")
            yield label, {k: float(v) for k, v in row.items()}


def observables(r):
    return np.array(
        [
            complex(r["r_ohm"], r["x_ohm"]),
            complex(r["e90_phi_real_v"], r["e90_phi_imag_v"]),
            complex(r["e45_theta_real_v"], r["e45_theta_imag_v"]),
        ]
    )


class PairEvidence(unittest.TestCase):
    def test_modal_powers_and_destructive_interference(self):
        for label, r in records():
            with self.subTest(label=label, modes=r["modes"]):
                plus = 1 / complex(r["r_common_ohm"], r["x_common_ohm"])
                minus = 1 / complex(r["r_differential_ohm"], r["x_differential_ohm"])
                self.assertAlmostEqual(2 / (plus + minus), observables(r)[0], places=11)
                self.assertAlmostEqual(plus.real / 4, r["common_accepted_w"], places=14)
                self.assertAlmostEqual(minus.real / 4, r["differential_accepted_w"], places=14)
                common = r["common_radiated_w"]
                differential = r["differential_radiated_w"]
                separate = r["lower_self_w"] + r["upper_self_w"]
                total = r["radiated_w"]
                self.assertGreater(total, 0)
                self.assertLess(total / separate, 0.01)
                self.assertAlmostEqual((separate + r["interference_w"]) / total, 1, places=10)
                self.assertAlmostEqual((common + differential) / total, 1, places=10)
                self.assertAlmostEqual(r["common_accepted_w"] / common, 1, places=10)
                self.assertAlmostEqual(r["differential_accepted_w"] / differential, 1, places=10)
                self.assertAlmostEqual(r["accepted_w"] / total, 1, places=10)

    def test_convergence_including_tip_constraint(self):
        rows = list(records())
        (ref,) = [r for label, r in rows if label == "reference"]
        np.testing.assert_allclose(
            observables(ref),
            [0.30782243 + 9.30002021j, 0.18208234 + 0.27388792j, -0.11406734 + 0.00737795j],
            rtol=1e-7,
        )
        checks = [
            (label, r)
            for label, r in rows
            if r["modes"] == 1024 or (label == "basis" and r["modes"] == 512)
        ]
        self.assertCountEqual(
            [label for label, _ in checks],
            [
                "reference",
                "basis",
                "rim",
                "tail",
                "tail",
                "mutual_tail",
                "mutual_tail",
                "branch",
                "panel",
                "angular",
            ],
        )
        for label, r in checks:
            self.assertEqual(r["frequency_hz"], 299792458)
            self.assertEqual(r["unknowns"], 2 * (r["modes"] - int(label == "rim")))
            for angle in ("90_theta", "45_phi"):
                self.assertEqual(r[f"e{angle}_real_v"], 0)
                self.assertEqual(r[f"e{angle}_imag_v"], 0)
            delta = observables(r) - observables(ref)
            self.assertLess(abs(delta[0]), 0.001)
            self.assertLess(max(abs(delta[1:] / observables(ref)[1:])), 0.0001)


@unittest.skipUnless(find_spec("scipy"), "spectral regeneration requires SciPy")
class PairSpectralChecks(unittest.TestCase):
    def test_mutual_kernel_against_two_explicit_ring_integrals(self):
        from tests.reference import cylinder_pair as pair

        angle = np.arange(48) * (2 * np.pi / 48)
        y = 0.004 * np.cos(angle)
        z = 0.004 * np.sin(angle)
        distance = np.hypot(y - y[:, None], 0.04 + z - z[:, None])
        k = pair.KAPPA
        q = np.array([0.0, 0.6 * k, 0.99 * k, 1.01 * k, 40.0, 100.0, 500.0])
        direct = []
        for x in q:
            argument = np.sqrt(abs(k**2 - x**2)) * distance
            if x < k:
                green = -0.25j * pair.special.hankel2(0, argument)
            else:
                green = pair.special.k0(argument) / (2 * np.pi)
            direct.append(green.mean())
        np.testing.assert_allclose(pair.mutual_green(q), direct, rtol=1e-12, atol=0)

    def test_both_conductors_and_phase_against_direct_block_solve(self):
        from tests.reference import cylinder as tube
        from tests.reference import cylinder_pair as pair

        k, n = pair.KAPPA, 32
        high = tube.high_integral(k, n, tube.CUTOFF, tube.PANEL_ORDER)
        own, cross = tube.operator(k, high, tube.BRANCH_ORDER), pair.mutual(n)
        matrix = np.block([[own, cross], [cross, own]])
        drive = tube.excitation(n)
        c = np.linalg.solve(matrix, np.concatenate((drive, np.zeros(n))))
        lower, upper = c[:n], c[n:]
        a90, a45, p1 = tube.radiation(k, lower)
        b90, b45, p2 = tube.radiation(k, upper)
        phase = np.exp(1j * k * 0.04 / np.sqrt(2))
        expected = np.array([1 / (drive @ lower), a90 + b90, -(a45 + b45 * phase)])
        regular, _ = pair.modes_at_port(own, cross)
        live = pair.row("basis", regular)
        saved = next(r for label, r in records() if label == "basis" and r["modes"] == n)
        np.testing.assert_allclose(observables(live), expected, rtol=1e-10)
        np.testing.assert_allclose(observables(saved), expected, rtol=1e-10)
        np.testing.assert_allclose([saved["lower_self_w"], saved["upper_self_w"]], [p1, p2])
