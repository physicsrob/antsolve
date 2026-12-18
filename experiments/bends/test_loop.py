"""Audit the torus evidence and independently check the surface integrals."""

import csv
from importlib.util import find_spec
from pathlib import Path
import unittest

import numpy as np

TABLE = Path(__file__).parent / "evidence/loop.csv"


def rows():
    with TABLE.open(encoding="utf-8") as stream:
        return [
            {k: v if k == "study" else float(v) for k, v in row.items()}
            for row in csv.DictReader(stream)
        ]


class TorusEvidence(unittest.TestCase):
    def test_port_work_and_angular_refinement(self):
        data = rows()
        self.assertEqual(len(data), 51)
        for row in data:
            z = complex(row["r_ohm"], row["x_ohm"])
            current = complex(row["i0_real_a"], row["i0_imag_a"])
            self.assertLess(abs(z * current - 1), 1e-13)
            self.assertGreater(row["accepted_w"], 0.0)
            self.assertEqual(row["accepted_w"], current.real / 2)
            self.assertLess(abs(row["radiated_w"] / row["accepted_w"] - 1), 1e-10)

        ref = [r for r in data if r["study"] == "reference"]
        self.assertEqual([r["radius_m"] for r in ref], [0.002, 0.005, 0.01])
        for best in ref:
            self.assertEqual(best["m_max"], 32)
            self.assertLess(best["sampled_defect_v"], 1e-11)
            controls = [r for r in data if r["radius_m"] == best["radius_m"] and r["m_max"] >= 24]
            self.assertEqual(len(controls), 8)
            for row in controls:
                for key in ("r_ohm", "x_ohm", "inner_abs_a", "outer_abs_a", "e90_imag_v"):
                    self.assertLess(abs(row[key] / best[key] - 1), 1e-10)

    def test_local_error_survives_port_convergence(self):
        tight = {
            r["m_max"]: r
            for r in rows()
            if r["radius_m"] == 0.002 and r["study"] in ("basis", "reference")
        }
        self.assertGreater(tight[0]["sampled_defect_v"], 0.5)
        self.assertGreater(tight[32]["inner_abs_a"] / tight[32]["outer_abs_a"], 20)
        self.assertLess(abs(tight[4]["x_ohm"] / tight[32]["x_ohm"] - 1), 3e-5)
        self.assertGreater(abs(tight[4]["outer_abs_a"] / tight[32]["outer_abs_a"] - 1), 0.07)
        self.assertGreater(tight[4]["sampled_defect_v"], 0.002)


@unittest.skipUnless(find_spec("scipy"), "live torus controls require SciPy")
class TorusCalculation(unittest.TestCase):
    def test_matrix_against_direct_field_projection(self):
        from experiments.bends import loop

        # Even extension of 17 points from the inner to the outer edge.
        test = np.cos(np.outer(np.arange(5), np.linspace(0, np.pi, 17))) / 16
        test[:, [0, -1]] *= 0.5
        for r in loop.RADII_M:
            direct = test @ loop.probe_operator(r, 4)
            np.testing.assert_allclose(loop.matrix(r, 4), direct, atol=3e-12, rtol=1e-11)

    def test_independent_collocation_at_full_order(self):
        from experiments.bends import loop

        for row in (r for r in rows() if r["study"] == "reference"):
            radius = row["radius_m"]
            # Match the unexpanded field pointwise on 33 rings. Use smaller
            # integration orders than the 17 probes recorded in the table.
            direct = loop.probe_operator(radius, 32, probes=33, n_phi=128, n_alpha=80)
            collocated = np.linalg.solve(direct, np.ones(33))
            c = np.linalg.solve(loop.matrix(radius, 32), np.eye(33)[0])
            np.testing.assert_allclose(collocated, c, atol=2e-11 * abs(c[0]), rtol=0)
            self.assertLess(abs((1 / collocated[0]).real / row["r_ohm"] - 1), 3e-8)
            z = 1 / c[0]
            self.assertLess(abs(z.real / row["r_ohm"] - 1), 1e-10)
            self.assertLess(abs(z.imag / row["x_ohm"] - 1), 1e-10)
            for i in range(3):
                recorded = complex(row[f"i{i}_real_a"], row[f"i{i}_imag_a"])
                self.assertLess(abs(c[i] / recorded - 1), 1e-10)

    def test_nested_port_error_is_quadratic_in_current_correction(self):
        from experiments.bends import loop

        matrix = loop.matrix(0.002, 32)
        drive = np.eye(33)[0]
        full = np.linalg.solve(matrix, drive)
        for terms in (1, 2, 3, 5):
            reduced = np.zeros_like(full)
            reduced[:terms] = np.linalg.solve(matrix[:terms, :terms], drive[:terms])
            error = full - reduced
            self.assertLess(abs(reduced @ matrix @ error), 1e-14)
            self.assertLess(abs(drive @ error - error @ matrix @ error), 1e-14)

    def test_power_for_an_arbitrary_current_and_signed_field(self):
        from experiments.bends import loop

        current = np.exp(1j * np.arange(5))
        for r in loop.RADII_M:
            resistance = loop.matrix(r, 4).real
            field, power = loop.radiation(r, current)
            self.assertLess(abs(np.vdot(current, resistance @ current) / (2 * power) - 1), 1e-11)
            # Direct broadside phase integral at observation direction +x,
            # electric component +y. No Bessel functions enter this check.
            angles = (2 * np.pi / 64) * np.arange(64)
            rho = r - loop.A * np.cos(angles)
            axial = current @ np.cos(np.outer(np.arange(5), angles))
            x = rho[:, None] * np.cos(angles)
            projected = np.exp(1j * loop.K * x) * np.cos(angles)
            direct = -0.5j * loop.ETA * loop.K * np.mean((rho * axial)[:, None] * projected)
            self.assertLess(abs(field / direct - 1), 1e-11)
