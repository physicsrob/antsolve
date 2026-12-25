"""Geometry-only checks of the shared coax roof exterior."""

import unittest
from dataclasses import replace

import numpy as np
import torch

from antsolve.solvers.joint.roof import coax_roof
from antsolve.solvers.joint.types import Currents


class Geometry(unittest.TestCase):
    def test_shared_midplane_and_open_case(self):
        roof = coax_roof(choke=True, port_panels=3)
        surface = roof.surface
        assert all(port.surface is surface for port in roof.ports)
        z = surface.xyz[:, :, 2]
        at_seam = (np.roll(z, 1, axis=1) == 0) & (np.roll(z, 2, axis=1) == 0)
        above = surface.mapping[at_seam & (z > 0)]
        below = surface.mapping[at_seam & (z < 0)]
        assert len(above) == 16
        assert set(above) == set(-below)
        free_faces, free_corners = np.nonzero(surface.mapping == 0)
        assert len(free_faces) == 8
        rim = surface.xyz[free_faces, (free_corners + 1) % 3]
        np.testing.assert_allclose(rim[:, 2], -0.417)
        np.testing.assert_allclose(np.linalg.norm(rim[:, :2] - [0.045, 0], axis=1), 0.015)

    def test_route_lengths_and_fixed_case(self):
        left, straight, right = (coax_roof(route=route) for route in (-1, 0, 1))
        assert left.tem_length == right.tem_length
        self.assertAlmostEqual(straight.tem_length, 0.384)
        u = np.linspace(0, 1, 8193)
        x = 0.060 * np.sin(np.pi * u)**4
        bend_length = np.hypot(np.diff(x), 0.300 / (len(u) - 1)).sum()
        self.assertAlmostEqual(right.tem_length, 0.024 + 0.060 + bend_length, places=8)
        np.testing.assert_allclose(
            left.shield.centers - [0.045, 0, 0],
            (right.shield.centers - [0.045, 0, 0]) * [-1, 1, 1],
        )
        refined = coax_roof(around=16, divisions=6, rings=3, vertical=2,
                            whip_axial=16, shield_axial=31, case_axial=6)
        for model in (left, straight, right, refined):
            np.testing.assert_array_equal(model.shield.centers[[0, -1]], right.shield.centers[[0, -1]])
            np.testing.assert_array_equal(model.shield.tangents[[0, -1]], [[0, 0, -1]] * 2)
            p = model.surface.points
            case = p[p[:, 2] < -0.372]
            np.testing.assert_allclose(case[:, :2].min(axis=0), [0.030, -0.015])
            np.testing.assert_allclose(case[:, :2].max(axis=0), [0.060, 0.015])
            self.assertAlmostEqual(case[:, 2].min(), -0.417)

    def test_large_detour_length(self):
        roof = coax_roof(detour=0.70, shield_axial=24)
        u = np.linspace(0, 1, 65537)
        x = 0.70 * np.sin(np.pi * u)**4
        bend_length = np.hypot(np.diff(x), 0.300 / (len(u) - 1)).sum()
        self.assertAlmostEqual(roof.tem_length - 0.384, bend_length - 0.300, delta=2e-9)

    def test_detour_requires_bend_intervals(self):
        for count in (1, 8):
            with self.subTest(shield_axial=count), self.assertRaisesRegex(
                ValueError, "increase shield_axial"
            ):
                coax_roof(shield_axial=count)
        coax_roof(shield_axial=9)
        coax_roof(route=0, shield_axial=1)

    def test_ring_at_z(self):
        shield = coax_roof().shield
        index = shield.index_at_z(-0.042)
        self.assertAlmostEqual(shield.centers[index, 2], -0.042)
        with self.assertRaisesRegex(ValueError, "no ring"):
            shield.index_at_z(-0.043)
        with self.assertRaises(ValueError):
            shield.index_at_z(np.nan)
        duplicate = replace(shield, centers=np.repeat(shield.centers, 2, axis=0))
        with self.assertRaisesRegex(ValueError, "ambiguous ring"):
            duplicate.index_at_z(-0.042)

    def test_drive_and_measured_current_orientations(self):
        for panels in (1, 3):
            with self.subTest(port_panels=panels):
                self.check_bands(coax_roof(choke=True, port_panels=panels), panels)

    def test_port_panels_preserves_existing_finer_cuts(self):
        options = dict(choke=True, whip_axial=[0, 0.001, 0.002, 0.004, 0.006, 0.160],
                       shield_axial=250, case_axial=20)
        ordinary = coax_roof(**options)
        refined = coax_roof(**options, port_panels=3)
        self.check_bands(refined, 4)
        np.testing.assert_array_equal(refined.surface.points, ordinary.surface.points)
        np.testing.assert_array_equal(refined.surface.triangles, ordinary.surface.triangles)

    def check_bands(self, model, panels):
        z = model.surface.xyz[:, :, 2]
        lo, hi = z.min(axis=1), z.max(axis=1)
        tol = 1e-12
        for port, bounds, direction in zip(
            (*model.ports, None),
            [(0.012, 0.018), (-0.372, -0.366), (-0.030, -0.024), (-0.381, -0.372)],
            [1, -1, -1, 0],
        ):
            inside = (lo >= bounds[0] - tol) & (hi <= bounds[1] + tol) & (hi > lo + tol)
            edges, counts = np.unique(np.column_stack((lo[inside], hi[inside])),
                                      axis=0, return_counts=True)
            assert len(edges) == panels
            assert np.all(counts == 16)
            np.testing.assert_allclose(edges[1:, 0], edges[:-1, 1], rtol=0, atol=tol)
            np.testing.assert_allclose([edges[0, 0], edges[-1, 1]], bounds, rtol=0, atol=tol)
            if port is not None:
                np.testing.assert_array_equal(port.drive[:, 2] != 0, inside)
                np.testing.assert_allclose(port.drive[inside, 2] * 0.006, direction)
                assert not np.any(port.drive[:, :2])

        for cuts, index in ((model.whip, -1), (model.shield, model.shield.index_at_z(-0.042))):
            j = torch.zeros(model.surface.n, dtype=torch.complex128)
            labels = cuts.labels[index]
            j[np.abs(labels) - 1] = torch.tensor(np.sign(labels) * (1 + 2j))
            current = cuts.measure(Currents(model.surface, torch.zeros(3), j))
            torch.testing.assert_close(current[index], torch.tensor(8 + 16j, dtype=j.dtype))
            faces, corners = np.nonzero(np.isin(model.surface.mapping, labels))
            opposite = model.surface.xyz[faces, corners]
            assert np.all((opposite - cuts.centers[index]) @ cuts.tangents[index] < 0)

    def test_invalid_geometry(self):
        for options in (dict(thickness=0), dict(offset=(0.14, 0)), dict(around=12),
                        dict(route=2), dict(detour=2), dict(shield_axial=0),
                        dict(offset=(0,)), dict(detour=np.nan),
                        dict(port_panels=0), dict(port_panels=1.5), dict(port_panels=10**9)):
            with self.subTest(options=options), self.assertRaises(ValueError):
                coax_roof(**options)
