"""Boundary conditions, sampling and physical scaling of the local PEC check."""

from dataclasses import replace
from math import hypot, sqrt
import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, TubePath, _resolution, round_dipole
from antsolve.solvers.joint.types import Currents


OPTIONS = dict(frequency_hz=150e6, order=4)


class LocalField(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.port = round_dipole(
            (0, 0, -0.5), (0, 0, 0.5), 0.002, 0.01, m=1, arm=4, parts=1, grading=2
        )
        cls.model = DefaultSolver().prepare_surfaces(cls.port, **OPTIONS)
        cls.state = cls.model.solve()

    def test_symmetry_voltage_and_rigid_translation(self):
        result = self.state.pec_residual(np.int64(1), angles=4)
        self.assertGreater(result.raw_axial_v_m, 0)
        self.assertGreater(result.seam_v_m, 0)
        self.assertAlmostEqual(result.total_v_m, hypot(result.axial_v_m, result.hoop_v_m))
        raw = hypot(result.raw_axial_v_m, result.raw_hoop_v_m)
        self.assertLess(abs(result.total_v_m - raw), result.seam_v_m)
        self.assertLess(result.hoop_v_m, 1e-8)
        self.assertLess(result.omitted_v_m, 1e-8)
        self.assertLess(result.approach_change_v_m, 1e-4)
        # Translation is large enough to lose all four approach distances
        # if the points are evaluated in global coordinates.
        shifted = self.model.solve(shifts=((2**40, 0, 0),), voltage=-2j)
        other = shifted.pec_residual([1], angles=4)
        self.assertAlmostEqual(other.total_v_m, 2 * result.total_v_m, places=8)
        self.assertAlmostEqual(other.seam_v_m, 2 * result.seam_v_m, places=8)

    def test_independent_rules_on_unequal_panels(self):
        tube = self.port.surface
        lo = tube.origin[1, 2]
        length = tube.length[1:3].sum()

        def manufactured(currents, k, points):
            x, y, z = points.T
            rho = np.hypot(x, y)
            h = (rho / tube.a - 1) / 0.0025
            u = (z - lo) / length
            self.assertGreater(h.min(), 0.99)
            self.assertGreater(u.min(), 0)
            self.assertLess(u.max(), 1)
            # A third power leaves extrapolated offsets 1 and 8. The
            # coarser angle grid misses the second harmonic entirely.
            hoop = 2 * x * y / rho**2
            axial = 1j * u**2 + h**3 / 8
            e = np.column_stack((-hoop * y / rho, hoop * x / rho, axial))
            return torch.from_numpy(e), None

        with (
            patch.object(_resolution, "_log_amplitudes", return_value=np.zeros((3, 3))),
            patch.object(_resolution.fields, "near", manufactured),
        ):
            value = self.state.pec_residual(range(1, 3), angles=4)
        self.assertAlmostEqual(value.approach_change_v_m, 7)
        self.assertAlmostEqual(value.omitted_v_m, sqrt(0.5))
        self.assertAlmostEqual(value.hoop_v_m, sqrt(0.5))
        self.assertAlmostEqual(value.axial_v_m, sqrt(1.2))
        self.assertAlmostEqual(value.total_v_m, sqrt(1.7))
        self.assertAlmostEqual(value.angle_change_v_m, sqrt(1.7) - sqrt(1.2))
        # 2-point Gauss misses 1/180 for u^4 on the unit interval.
        lost = sum((tube.length[1:3] / length) ** 5) / 180
        self.assertAlmostEqual(value.ring_change_v_m, sqrt(1.7) - sqrt(1.7 - lost))

    def test_panel_two_and_a_half_radii_long(self):
        port = round_dipole((0, 0, -0.5), (0, 0, 0.5), 0.048, 0.04, m=0, arm=4, parts=1, grading=1)
        state = DefaultSolver().solve_surfaces(port, frequency_hz=145e6, order=6)
        result = state.pec_residual(1, angles=2)
        # Direct 76-node-per-side integration in experiments/lab/local/dipole.py.
        reference = 0.916108284657
        self.assertLess(abs(result.total_v_m / reference - 1), 0.04)
        self.assertLess(result.raw_axial_v_m, 0.75 * reference)

    def test_reject_ends_drive_and_invalid_rules(self):
        for panels in (0, 8, 3, 4, 5, -1, [1, 3], [2, 1], [1, 1], True, [], [1.0], [[1]]):
            with self.subTest(panels=panels), self.assertRaises(ValueError):
                self.state.pec_residual(panels)
        for bad in (
            dict(body=1),
            dict(body=False),
            dict(rings=1),
            dict(angles=3),
            dict(angles=5.0),
        ):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                self.state.pec_residual(1, **bad)
        with self.assertRaisesRegex(ValueError, "prepared solve"):
            replace(self.state).pec_residual(1)

    def test_custom_drive_support_survives_mutation_and_underflow(self):
        gradient = np.zeros(9)
        gradient[1] = -np.nextafter(0.0, 1.0)
        gradient[7] = 1
        extra = Port(self.port.surface, gradient)
        system = DefaultSolver().prepare_surfaces((self.port, extra), **OPTIONS)
        gradient[1] = 0
        # The second drive is shorted. Its complete original support is
        # still excluded, including a tested weight rounded to zero.
        (state,) = system.solve_drives([[1, 0]])
        with self.assertRaisesRegex(ValueError, "undriven"):
            state.pec_residual(1)

    def test_loss_receive_live_and_bend(self):
        lossy = DefaultSolver().solve_surfaces(self.port, conductivity=5.8e7, **OPTIONS)
        with self.assertRaisesRegex(ValueError, "perfect conductor"):
            lossy.pec_residual(1)
        rx = self.model.solve(voltage=0, incident=((1, 0, 0), (0, 0, 1)))
        with self.assertRaisesRegex(ValueError, "transmitting"):
            rx.pec_residual(1)
        live = self.model.solve(voltage=torch.tensor(1.0, requires_grad=True))
        with self.assertRaisesRegex(ValueError, "no_grad"):
            live.pec_residual(1)
        path = TubePath((0, 0, 0), (0, 0, 1))
        path.line(0.1, 3).arc(0.02, (1, 0, 0), 1).line(0.1, 2).line(0.01, 1, drive=True)
        elbow = DefaultSolver().solve_surfaces(path.port(0.002, m=0), **OPTIONS)
        for i in (2, 3, 4):
            with self.assertRaisesRegex(ValueError, "straight"):
                elbow.pec_residual(i)

    def test_clearance_includes_applied_shifts(self):
        (body,) = self.state.currents
        other = Currents(body.surface, torch.tensor([0.00401, 0, 0]), body.j)
        with self.assertRaisesRegex(ValueError, "clearance"):
            _resolution._air((body, other), 0, (1,))
        _resolution._air((body, replace(other, shift=2 * other.shift)), 0, (1,))


class StaticProfiles(unittest.TestCase):
    def test_long_panel_static_mean(self):
        width = 10000
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(3 * width, 3).tube(1, m=0)
        trace = np.zeros((4, 4, 2))
        x, _ = np.polynomial.legendre.leggauss(4)
        t = width * (1 + x)[:, None] / 2
        # At all four interior rings t > 690. Use the far expansion
        # of the mean ring potential and then restore the unsampled tail.
        trace[:, :, 0] = np.pi * (1 / t - 1 / t**3 + 2.25 / t**5)
        amplitude = np.array([[1.0], [0.0]])
        axial, hoop, raw, _, _ = _resolution._sample(trace, amplitude, tube, 1)
        self.assertLess(raw, axial / 4)
        self.assertEqual(hoop, 0)
        tail = np.pi**2 * (1 / width - 2 / (3 * width**3))
        # Independent half-line integral from field/local/evidence/profile.csv.
        self.assertAlmostEqual(width * axial**2 + tail, 17.34237466253118, places=7)

    def test_hoop_primitive_and_path_reversal(self):
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(12, 3).tube(1, m=1)
        trace = np.zeros((4, 8, 2))
        amplitude = np.array([[0, 1, 0], [0, 0.3, 0]], dtype=complex)
        # An angularly varying jump has a hoop component even if its
        # field happens to vanish at all four axial sample positions.
        a, h, raw, _, _ = _resolution._sample(trace, amplitude, tube, 1)
        self.assertGreater(h, 0)
        self.assertGreater(a, 0)
        self.assertEqual(raw, 0)
        reverse = _resolution._sample(trace, amplitude[::-1], tube, 1)
        self.assertAlmostEqual(a, reverse[0])
        self.assertAlmostEqual(h, reverse[1])
        # For cos(phi) jumps the azimuthal derivative is -sin(phi).
        # Independently integrate the primitive as asinh(t/chord).
        nodes, weights = np.polynomial.legendre.leggauss(96)
        s, w = (nodes + 1) / 2, weights / 2
        phi = np.pi * s**3
        chord = 2 * np.sin(phi / 2)
        weight = np.cos(phi) * np.pi * 3 * s**2 * w

        def primitive(t):
            return np.arcsinh(t[:, None] / chord) @ weight

        def angular_factor(u):
            return 0.3 * primitive(4 * (1 - u)) - primitive(4 * u)

        u, _ = np.polynomial.legendre.leggauss(4)
        trace[:, :, 1] = angular_factor((1 + u) / 2)[:, None] * np.sin(np.arange(8) * np.pi / 4)
        measured = _resolution._sample(trace, amplitude, tube, 1)[1]
        z = s**3 / 2
        integral = 0.75 * (w * s**2) @ (angular_factor(z) ** 2 + angular_factor(1 - z) ** 2)
        self.assertAlmostEqual(measured, sqrt(integral), places=7)
        # A null needs no relative scale or tolerance.
        np.testing.assert_array_equal(_resolution._sample(0 * trace, 0 * amplitude, tube, 1), 0)
