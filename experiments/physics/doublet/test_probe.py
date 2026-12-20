"""Check field normalization, modal signs and the frozen ring predictions."""

import unittest

import numpy as np

from ...bends import fields, geometry, surface, tables
from . import probe, study


def rows(name):
    return tables.read(study.EVIDENCE, name)


class RingProbeTest(unittest.TestCase):
    def test_known_straight_moments(self):
        tube = geometry.doublet(2, exchange=1)
        test = probe.Probe(tube, 3)
        center = np.argmin(abs(test.z - 8))
        # A unit common second cosine and a j-volt differential first sine.
        # Both solver frames face the gap at -pi/2.
        residual = np.zeros((2 * tube.n - 1) * 7 + tube.n, complex)
        for side, nodes in zip((1, -1), test.nodes, strict=True):
            group = nodes[center]
            residual[7 * group + 3] = -side
            residual[7 * group + 1] = side * 1j
        voltage, field = test.scores(residual)
        np.testing.assert_allclose(voltage[center], [1, 1], atol=1e-14)
        length = 0.63
        mass = length / 3 + tube.a**2 / (length * np.array([4, 1]))
        expected = 1 / np.sqrt(2 * length * mass)
        np.testing.assert_allclose(field[center], expected, rtol=1e-14)
        self.assertFalse(field[np.arange(len(field)) != center].any())

    def test_mass_against_physical_hoop_and_axial_currents(self):
        t = geometry.doublet(1, exchange=1)
        p = probe.Probe(t, 4)
        vector, div = surface._maps(t, 4, True)
        u, w = np.polynomial.legendre.leggauss(4)
        u = (u + 1)[:, None] / 2
        basis = fields.modes(np.arange(96) * 2 * np.pi / 96, 4)
        rng = np.random.default_rng(57)
        for j in (0, 8, -1):
            g = rng.normal(size=8)
            x = np.zeros(vector.shape[1])
            for i, frame in zip(p.nodes, p.frames, strict=True):
                x[9 * i[j] + 1 : 9 * i[j] + 9] = frame @ g
            self.assertEqual(np.linalg.norm(div @ x), 0)
            panels = (vector @ x).reshape(t.n, -1)
            total = 0
            for i in np.nonzero(panels.any(axis=1))[0]:
                h = 1 - t.a * (basis[:, 1:3] @ t.curvature[i])
                axial = ((1 - u) * panels[i, :9] + u * panels[i, 9:18]) @ basis.T
                hoop = (basis @ panels[i, 18:27]) / h
                density = h * (axial**2 + hoop**2)
                total += t.length[i] * (w @ density.mean(axis=1)) / 2
            self.assertAlmostEqual(total / 2, g @ p.gram[j] @ g, delta=1e-13)

    def test_rank_and_control_failures(self):
        for name, raw_hits, local_hits in (
            ("probe1", 11, 7),
            ("probe2", 5, 3),
            ("reserved_probe", 5, 6),
        ):
            data = [r for r in rows(name) if r["test_order"] == "3"]
            paired = [r for r in data if r["space"] == "CD"]
            local = [r for r in data if r["space"] == "local"]
            self.assertEqual((len(paired), len(local)), (12, 8))
            self.assertEqual(sum(r["voltage_z_m"] == r["peak_z_m"] for r in paired), raw_hits)
            self.assertEqual(sum(r["field_z_m"] == r["peak_z_m"] for r in local), local_hits)
            for r in paired:
                self.assertEqual(r["field_z_m"], r["peak_z_m"])
                self.assertLess(float(r["field_second_rel"]), 1)
            for mode in ("cm", "dm"):
                for key in ("field_max", "peak_a"):
                    values = [float(r[key]) for r in paired if r["mode"] == mode]
                    self.assertTrue(np.all(np.diff(values) < 0))

    def test_fourth_harmonic(self):
        frozen = {
            (r["bands"], r["mode"]): r["field_z_m"]
            for r in rows("probe1")
            if r["test_order"] == "4" and r["space"] == "CD"
        }
        audit = rows("probe4")
        self.assertEqual(len(audit), 12)
        self.assertEqual(sum(r["predicted_z_m"] == r["ring3_m"] for r in audit), 8)
        for r in audit:
            self.assertEqual(r["predicted_z_m"], frozen[r["bands"], r["mode"]])
            self.assertEqual(r["predicted_z_m"], r["ring4_m"])
        for r in rows("rectangular"):
            self.assertLess(float(r["max_difference_v"]), 3e-13)
            for mode in ("cm", "dm"):
                a, b = (float(r[f"{key}_{mode}_v_m"]) for key in ("matrix", "direct"))
                self.assertLess(abs(b / a - 1), 2e-6)
