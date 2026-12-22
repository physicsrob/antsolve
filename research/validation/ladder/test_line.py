"""Focused numerical checks for the alternate line calculation. No site solve."""

import unittest

import numpy as np

from experiments.field.reference.radiation import flux
from .cuts import A, B, GAP, JACKET, Z
from .edge import centerline
from .line import ETA, K, Wire, free, gauss, static, wire
from .line_wall import illuminate, moments


class Line(unittest.TestCase):
    def test_line_interpolation(self):
        w = wire(1, level=2)
        v = centerline(w)
        np.testing.assert_array_equal(
            v.nodes[:-1][~np.isin(v.sections, [2, 6])],
            w.nodes[:-1][~np.isin(w.sections, [2, 6])],
        )
        np.testing.assert_array_equal(w.drive()[w.drive() != 0], v.drive()[v.drive() != 0])
        np.testing.assert_allclose(
            np.bincount(w.sections, weights=w.length),
            np.bincount(v.sections, weights=v.length),
            rtol=1e-13,
        )
        for structure in (w, v):
            z = structure.nodes[1:-1, 2]
            direction = np.sign(structure.nodes[1:-1, 1])
            currents = direction * (z + (1 + 2j) * direction)
            p, q = structure.pair(currents)
            np.testing.assert_allclose((p + q) / 2, Z, atol=1e-13)
            np.testing.assert_allclose((p - q) / 2, 1 + 2j, atol=1e-13)

    def test_electrostatic_moments(self):
        # Distinct segments with a skew projected crossing near the feed.
        w = Wire(
            np.array([[0, 0, 1], [0.003, 0, 1], [0.001, 0.002, 1], [0.002, 0.002, 1.004]]), None
        )
        t, weight = gauss(24)
        scalar, vector = static(w, np.array([0]), np.array([2]), t, weight)
        targets = w.nodes[0] + np.outer(t, w.vector[0])
        sources = w.nodes[2] + np.outer(t, w.vector[2])
        r2 = np.sum((targets[:, None] - sources) ** 2, axis=2)
        g, h = (1 / np.sqrt(r2 + r * r) for r in (A, B))
        hats = np.column_stack([1 - t, t]) * weight[:, None]
        np.testing.assert_allclose(
            scalar[0], [weight @ g @ weight, weight @ (h - g) @ weight], rtol=1e-12
        )
        np.testing.assert_allclose(
            vector[0], hats.T @ g @ hats * w.length[0] * w.length[2], rtol=1e-12
        )

    def test_dyad_from_integrated_charge(self):
        # Integrate charge times grad G by parts to check the point current dyad.
        w = wire(1)
        current = np.sin(np.arange(w.n)) * (1 + 1j)
        target = np.array([0.02, 0.226, 2.5])
        actual = illuminate(moments(w, 12, near=True), target[None]) @ current
        t, weight = gauss(48)
        dr = target - (w.nodes[:-1, None] + w.vector[:, None] * t[None, :, None])
        r = np.linalg.norm(dr, axis=2)
        g = np.exp(-1j * K * r) / r
        node = np.r_[0, current, 0]
        values = node[:-1, None] + t * np.diff(node)[:, None]
        j = K * K * w.vector[:, None] * values[:, :, None]
        grad = -dr * ((1 + 1j * K * r) / r**2 * np.diff(node)[:, None])[:, :, None]
        expected = (
            -1j * ETA / (4 * np.pi * K) * np.sum((j + grad) * (g * weight)[:, :, None], axis=(0, 1))
        )
        np.testing.assert_allclose(actual, expected, rtol=1e-9)

    def test_energy_and_orientations(self):
        w = wire()
        air, copper, coat = free(w)
        v = w.drive()
        current = np.linalg.solve(air + copper + coat, v)
        a, b = w.pair(current)
        self.assertLess(np.max(abs(a + b)), 1e-11)
        self.assertGreater(np.max(abs(a - b)), 0.001)
        for short in (False, True):
            self.assertAlmostEqual(w.drive(short).sum(), 1)
        view = moments(w, 4)
        sky = flux(view.xyz, view.points(current), False).sum()
        rx = np.vdot(current, air @ current).real / 2
        self.assertLess(abs(sky / rx - 1), 1e-8)
        self.assertGreater(np.vdot(current, copper @ current).real, 0)
        self.assertGreater(np.vdot(current, coat @ current).real, 0)

    def test_long_line_scale(self):
        # Differential quasi-TEM limit for the same coating. Full-wave infinite
        # pair with PEC cores in experiments/sleeve/line/modes.csv, row 2.
        la, lb = (np.log(np.hypot(GAP, a) / a) for a in (A, B))
        loaded = la + (1 - 1 / JACKET) * (lb - la)
        z = ETA / np.pi * np.sqrt(la * loaded)
        beta = K * np.sqrt(la / loaded)
        self.assertLess(abs(z / (455.104516 + 0.047430j) - 1), 0.001)
        self.assertLess(abs(beta / (0.153366795 - 1.5982e-5j) - 1), 0.001)


if __name__ == "__main__":
    unittest.main()
