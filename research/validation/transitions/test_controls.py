"""Controls independent of rerunning the surface integrations."""

from math import pi
from types import SimpleNamespace
import unittest

import numpy as np
import torch

from ..modes.balance import phase_test
from . import angelakos
from .board import FR4, line, replace, taper
from .compare import GRID, HERE, blocks, receive, terminal_report
from .launch import strand
from .terminal import voltage


class Controls(unittest.TestCase):
    def test_image_line(self):
        for label, setting in angelakos.VARIATIONS.items():
            with self.subTest(label):
                drive = angelakos.port(pi, **setting)
                tube = drive.surface
                tip = tube.origin[-1] + tube.tangent[-1] * tube.length[-1]
                np.testing.assert_allclose(tip, (0.2, 0, 0), atol=1e-14)
                np.testing.assert_allclose(tube.origin[0], (-0.2, 0, 0), atol=1e-14)
                np.testing.assert_allclose(tube.origin[tube.section == 4, 0], -0.0098)
                np.testing.assert_allclose(tube.origin[tube.section == 10, 0], 0.0098)
                np.testing.assert_allclose(
                    tube.origin[tube.section == 7, 2], -0.6 if label == "longer" else -0.5
                )
                self.assertAlmostEqual(tube.length @ drive.drive, 1.0)

    def test_path_voltage(self):
        z = np.array([-0.09, -0.12, -0.36])

        def potential(s):
            return np.exp(-2j * s) - 0.3j * np.exp(2j * s)

        def field(p):
            self.assertTrue(np.all(abs(p[:, 0]) < 0.00317))
            e = np.zeros_like(p, dtype=complex)
            e[:, 0] = -potential(p[:, 2]) / 0.00634
            return torch.from_numpy(e), None

        state = SimpleNamespace(near_field=field)
        np.testing.assert_allclose(voltage(state, z, 8), potential(z), atol=1e-14, rtol=0)

    def test_planar_ports(self):
        tx, rx = strand(10)
        self.assertIs(tx.surface, rx.surface)
        xyz = tx.surface.xyz
        np.testing.assert_allclose(np.ptp(tx.surface.points, axis=0), (0.760, 0.080, 0))
        np.testing.assert_allclose(xyz[:, :, 2], 0.010)
        for side, port in ((-1, tx), (1, rx)):
            driven = port.drive[:, 1] != 0
            span = xyz[driven]
            gradient = port.drive[driven, 1]
            self.assertEqual(len(span), 4)
            np.testing.assert_allclose(np.ptp(span[:, :, 1], axis=1) * abs(gradient), 1.0)
            self.assertTrue(np.all(span[:, :, 0] * side >= 0.375))
            self.assertTrue(np.all(span[:, :, 1] * gradient[:, None] < 0))

    def test_plane_replacement(self):
        hz = np.array([50e6, 500e6, 1e9])
        index, z = line(np.linspace(0.0, 1.0, 10), FR4)
        self.assertTrue(np.all(index.imag < 0))
        self.assertTrue(np.all((index.real > 1) & (z.real > 0)))
        unit = np.broadcast_to(np.eye(2), (len(hz), 2, 2))
        np.testing.assert_allclose(np.linalg.det(taper(hz, 1.0, FR4, 128)), 1.0, atol=1e-13)
        # A matched through line before the change remains reciprocal,
        # and the lossy sections cannot deliver more than the incident power.
        through = unit[:, :, ::-1]
        np.testing.assert_allclose(replace(through, hz, 1.0, 1.0), through, atol=1e-13)
        loaded = replace(through, hz, 1.0)
        np.testing.assert_allclose(loaded[:, 0, 1], loaded[:, 1, 0])
        self.assertLess(np.linalg.svd(loaded, compute_uv=False).max(), 1.0)

    def test_receiver_conventions(self):
        samples = np.loadtxt(HERE / "measurements.csv", delimiter=",", skiprows=1)
        for n in (2, 3):
            for h in blocks(samples, n, GRID, measured=True):
                for phase in (-2, 0, 2):
                    c, d, level = receive(h, phase)
                    np.testing.assert_allclose(level, phase_test(h, phase), rtol=0, atol=1e-10)
                    moved = receive(h * np.exp(0.4j), phase)
                    np.testing.assert_allclose(c / d, moved[0] / moved[1], atol=1e-14)

    def test_terminal_currents(self):
        terminal_report(HERE / "terminal.csv")
