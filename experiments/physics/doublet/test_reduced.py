"""Check the two-wire projection, current continuity and arm interchange."""

import unittest

import numpy as np
from scipy import sparse

from ...bends import geometry, surface, tables
from . import reduced, solve, study


def results(name):
    return {
        (r["space"], int(r["bands"])): {k: float(v) for k, v in r.items() if k != "space"}
        for r in tables.read(study.EVIDENCE, name)
    }


class ProjectionTest(unittest.TestCase):
    def test_shapes_and_charge_on_matched_cuts(self):
        # Check the facing convention with an independent physical profile.
        # At the middle of either straight, angle -pi/2 faces the other wire.
        t = geometry.doublet(2, exchange=1)
        up, down, heights = reduced.line(t)
        i = np.argmin(abs(heights - 8))
        self.assertAlmostEqual(heights[i], 8)
        p = reduced.projection(t, "CD", 3)
        width = 7
        m = np.arange(1, 4)
        rotation = np.stack([np.cos(-m * np.pi / 2), np.sin(-m * np.pi / 2)], axis=1)
        for mode, ratio in study.shapes().items():
            x = np.zeros(p.shape[0])
            moments = ratio / 2
            third = (-1 if mode == "C" else 1) * (1 / 50) ** 3
            # Use a discrete image recurrence to check the two shape columns.
            image = 0.0
            expected = np.zeros(3)
            for k in range(10):
                next_image = 1 / (50 - image)
                weight = (-1) ** k if mode == "C" else -1
                expected += weight * (image**m - next_image**m)
                image = next_image
            np.testing.assert_allclose(expected[:2], moments, atol=1e-14, rtol=0)
            self.assertLess(abs(expected[2] / third - 1), 0.002)
            for side, panel in ((1, up[i]), (-1, down[i])):
                joint = t.joint[panel, 0 if side == 1 else 1]
                shape = (expected[:, None] * rotation).ravel()
                sign = 1 if mode == "C" else side
                for index, multiplier in ((joint - 1, side * sign), (t.n - 1 + panel, sign)):
                    x[width * index + 1 : width * (index + 1)] = multiplier * shape
            np.testing.assert_allclose(p @ (p.T @ x), x, atol=1e-14, rtol=0)

    def test_divergence_free_current(self):
        t = geometry.doublet(exchange=1)
        p = reduced.projection(t, "CD", 3)
        mapped, div = surface._maps(t, 3, True)
        # Random nonconstant axial modes cross the interface. Zero charge
        # requires the reconstructed hoop current to cancel dI/ds exactly.
        x = p @ np.random.default_rng(23).standard_normal(p.shape[1])
        x[7 * (t.n - 1) :] = 0
        x[: 7 * (t.n - 1) : 7] = 0
        self.assertEqual(np.linalg.norm(div @ x), 0)
        panel = (mapped @ x).reshape(t.n, -1)
        np.testing.assert_allclose(panel[:-1, 7:14], panel[1:, :7], atol=1e-15, rtol=0)
        axial = (panel[:, 7:14] - panel[:, :7]) / t.length[:, None]
        hoop = panel[:, 14:21] / t.a
        gradient = np.zeros_like(axial)
        gradient[:, 1::2] = hoop[:, 2::2] * np.arange(1, 4)
        gradient[:, 2::2] = -hoop[:, 1::2] * np.arange(1, 4)
        self.assertLess(np.linalg.norm(axial + gradient) / np.linalg.norm(axial), 1e-14)

    def test_recorded_spaces(self):
        for name, level, order in (("solutions1", 1, 3), ("solutions2", 2, 3), ("audit", 1, 4)):
            t = geometry.doublet(level, exchange=1)
            data = results(name)
            for (space, bands), row in data.items():
                p = reduced.projection(t, space, bands, order)
                self.assertLess(abs(p.T @ p - sparse.eye(p.shape[1])).max(), 1e-13)
                self.assertEqual(p.shape[1], row["unknowns"])
                self.assertLess(row["residual"], 1e-10)
                self.assertLess(abs(row["power_rel"]), 1e-10)
                if name == "audit":
                    self.assertLess(row["subtraction_gap_ohm"], 1e-8)
            local, d, cd = [data[s, 3] for s in ("local", "D", "CD")]
            self.assertEqual(local["unknowns"], cd["unknowns"])
            self.assertEqual(d["unknowns"], cd["unknowns"])
            self.assertLess(cd["cm_peak_a"], local["cm_peak_a"] / 4)
            self.assertLess(cd["dm_peak_a"], local["dm_peak_a"] / 10)
            self.assertLess(cd["cm8_c2_rel"], d["cm8_c2_rel"] / 50)
            self.assertLess(cd["delta_z_ohm"], 2e-8)
            self.assertLess(cd["pattern_rel"], 1e-10)
            for key in ("cm_peak_a", "dm_peak_a"):
                peaks = [data["CD", i][key] for i in range(6) if ("CD", i) in data]
                self.assertTrue(np.all(np.diff(peaks) < 0))
            for (space, _), row in data.items():
                if space == "CD":
                    for mode in ("cm", "dm"):
                        self.assertAlmostEqual(
                            row[mode + "_peak_z_m"], 14.99 - row["upper_mm"] * 1e-3
                        )
            if order == 3:
                saved = study.mean_currents()
                for m in (1, 2):
                    self.assertLess(
                        abs(
                            tables.impedance(data[f"F{m}", 0])
                            - tables.impedance(saved[level, m, 1])
                        ),
                        1e-6,
                    )

    def test_swapped_arms_live(self):
        equation = reduced.Equation(geometry.doublet(1, exchange=-1))
        recorded = results("solutions1")
        for key in (("F3", 0), ("CD", 3)):
            row = recorded[key]
            sol = equation.solve(*key)
            cm, dm = solve.modes(sol, 8)[:, 0]
            self.assertLess(abs(sol.z - tables.impedance(row)), 1e-6)
            self.assertLess(abs(cm + study.phasor(row, "cm8")), 2e-13)
            self.assertLess(abs(dm - study.phasor(row, "dm8")), 2e-13)
