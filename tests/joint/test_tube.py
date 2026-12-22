"""Mesh geometry and the dual use of the fixed one-volt drive."""

import unittest

import numpy as np
import torch

from antsolve.solvers.joint import metal, tube


class DipoleTests(unittest.TestCase):
    def test_oriented_rings_and_free_rims(self):
        for end in ((1, 1, 2), (-2, 2, 3), (1.1, -0.1, 1.2)):
            start = (1, 1, 1)
            axis = np.subtract(end, start, dtype=float)
            length = np.linalg.norm(axis)
            axis /= length
            n = 7
            s = tube.dipole(start, end, 0.01, 0.2, around=np.int64(n)).surface
            rings = s.points.reshape(27, n, 3)
            centers = rings.mean(axis=1)
            np.testing.assert_allclose(centers[[0, -1]], [start, end], atol=1e-15)
            self.assertTrue(np.all(np.diff(centers @ axis) > 0))
            offsets = rings - centers[:, None]
            np.testing.assert_allclose(np.linalg.norm(offsets, axis=2), 0.01, atol=1e-15)
            np.testing.assert_allclose(offsets @ axis, 0, atol=1e-15)
            a, b, c = s.xyz.transpose(1, 0, 2)
            normals = np.cross(b - a, c - a)
            self.assertTrue(np.all((normals * (a - start)).sum(axis=1) > 0))
            self.assertEqual(s.n, (3 * 26 - 1) * n)
            free, opposite = np.where(s.mapping == 0)
            self.assertEqual(len(free), 2 * n)
            rim = s.triangles[free, (opposite + 1) % 3]
            np.testing.assert_array_equal(np.sort(rim), np.r_[0:n, 26 * n : 27 * n])

    def test_fixed_voltage_span_and_direction(self):
        axis = np.array([0.0, 0.6, 0.8])
        center = np.array([0.0, 0.18, 0.0])
        start = center - 0.25 * axis
        end = center + 0.25 * axis
        span = 0.5 / 21
        for level in (1, 2):
            for direction in (1, -1):
                p, q = (start, end) if direction == 1 else (end, start)
                port = tube.dipole(p, q, 0.001, span, level=level)
                vertices = port.surface.xyz
                z = (vertices - center) @ axis
                active = np.abs(z.mean(axis=1)) < span / 2
                self.assertEqual(active.sum(), level * 2 * 8 * 2)
                np.testing.assert_allclose(
                    [z[active].min(), z[active].max()], [-span / 2, span / 2]
                )
                expected = direction * np.outer(active, axis) / span
                np.testing.assert_allclose(port.drive, expected)
                # Line integral of E along a generator of the polygon.
                dz = np.diff(port.surface.points[::8], axis=0)
                self.assertAlmostEqual(np.sum(port.drive[::16] * dz), 1.0, places=13)

    def test_measured_current_is_total_axial_flux(self):
        # Impose a known total current along the polygon away from the open
        # ends and superimpose an independent circulating surface current.
        # The unpaired rim fluxes vanish and cannot enter the drive.
        axis = np.array([2.0, -1.0, 2.0]) / 3
        radius = 0.001
        n = 8
        port = tube.dipole(-axis, axis, radius, 0.08, around=n)
        vertices = port.surface.xyz
        normals = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        normals /= np.linalg.norm(normals, axis=1, keepdims=True)
        perimeter = 2 * radius * n * np.sin(np.pi / n)
        current = 0.3 - 0.4j
        density = current * axis / perimeter + 11j * np.cross(axis, normals)
        edges = np.roll(vertices, 1, axis=1) - np.roll(vertices, -1, axis=1)
        outward = np.cross(edges, normals[:, None, :])
        flux = np.einsum("tav,tv->ta", outward, density)
        labels = port.surface.mapping
        x = np.empty(port.surface.n, dtype=complex)
        x[labels[labels > 0] - 1] = flux[labels > 0]
        np.testing.assert_allclose(-x[abs(labels[labels < 0]) - 1], flux[labels < 0], atol=1e-11)
        self.assertAlmostEqual(metal.drive(port) @ x, current, places=11)

    def test_nonuniform_feed_current_from_surface_divergence(self):
        # Evaluate current across each ring cut using the divergence theorem.
        # At a fraction t up a band, the area below that cut is 2t-t² of
        # the lower triangle and t² of the upper. Each has constant divergence.
        # Their mean fractions across the band are therefore 2/3 and 1/3.
        n, level = 5, 3
        port = tube.dipole((0, 0, -0.5), (0, 0, 0.5), 0.002, 0.1, around=n, level=level)
        rng = np.random.default_rng(293)
        x = rng.normal(size=port.surface.n) + 1j * rng.normal(size=port.surface.n)
        labels = port.surface.mapping
        flux = np.r_[0, x][np.abs(labels)] * np.sign(labels)
        driven = flux.reshape(-1, n, 2, 3)[12 * level : 14 * level]
        incoming = -driven[:, :, 0, 2].sum(axis=1)
        lower, upper = driven.sum(axis=(1, 3)).T
        average = incoming + (2 * lower + upper) / 3
        self.assertAlmostEqual(metal.drive(port) @ x, average.mean(), places=12)

    def test_reject_invalid_parameters_before_allocation(self):
        good = dict(start=(0, 0, 0), end=(0, 0, 1), radius=0.001, span=0.05)
        for bad in (
            dict(start=(0, 0)),
            dict(end=(0, 0, 0)),
            dict(start=(0, 0, np.inf)),
            dict(radius=-1),
            dict(span=0),
            dict(span=1),
            dict(span=[0.01]),
            dict(span=np.nan),
            dict(around=2),
            dict(level=True),
            dict(level=1.0),
            dict(level=0),
            dict(around=10**9),
            dict(level=2**70),
            dict(radius=torch.tensor(0.001, requires_grad=True)),
            dict(end=(0, 0, torch.tensor(1.0, requires_grad=True))),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                tube.dipole(**(good | bad))
