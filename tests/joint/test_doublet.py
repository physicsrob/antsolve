"""A known wire path, tilted ladder line and a finite wall beside the feeder."""

from math import pi
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import (
    Jacket,
    LadderFedDoublet,
    Port,
    TubePath,
    align_jacket,
    box,
    ladder_fed_doublet,
)
from antsolve.solvers.joint.feeder import pair_currents


def antenna(separation=0.050, **changes):
    a, b = -separation / 2, separation / 2
    inputs = dict(
        minus_tip=(-10, a, 15),
        plus_tip=(10, b, 15),
        feed=((0, a, 1), (0, b, 1)),
        line_vector=(0, 0, 14),
        radius=0.001,
        arm_bend_radius=0.010,
        feed_bend_radius=0.005,
    )
    return ladder_fed_doublet(**{**inputs, **changes})


class DoubletGeometry(unittest.TestCase):
    def test_matches_the_explicit_route(self):
        # Independently set the lengths of all straight parts after rounding.
        manual = TubePath((-10, -0.025, 15), (1, 0, 0), first=(0, 0, 1))
        manual.line(9.990, 6).arc(0.010, (0, 0, -1), 2)
        manual.line(13.985, 8).arc(0.005, (0, 1, 0), 2)
        manual.line(0.040, 3, drive=True).arc(0.005, (0, 0, 1), 2)
        manual.line(13.985, 8).arc(0.010, (1, 0, 0), 2).line(9.990, 6)
        expected = manual.port(0.001, m=2)
        result = antenna(arm_panels=6, line_panels=8, bend_panels=2, drive_panels=3, grading=1, m=2)
        self.assertIsInstance(result, Port)
        self.assertEqual(result.surface.m, 2)
        for field in ("origin", "tangent", "length", "curvature", "e1", "e2"):
            with self.subTest(field=field):
                np.testing.assert_allclose(
                    getattr(result.surface, field), getattr(expected.surface, field), atol=1e-14
                )
        np.testing.assert_allclose(result.drive, expected.drive)

    def test_fixed_drive_on_two_different_spacings(self):
        for spacing, left in ((0.050, 9), (0.080, 10)):
            port = antenna(spacing, minus_tip=(-left, -spacing / 2, 15), drive_span=0.020)
            t = port.surface
            panels = np.flatnonzero(port.drive)
            np.testing.assert_allclose(t.origin[panels[0]], (0, -0.010, 1), atol=1e-14)
            np.testing.assert_allclose(t.frame(panels[-1], 1)[0], (0, 0.010, 1), atol=1e-14)
            self.assertAlmostEqual(port.drive @ t.length, 1)
            self.assertAlmostEqual(t.length.sum(), left + 10 + 28 + spacing + (pi - 4) * 0.015)
            self.assertFalse(t.length.flags.writeable)
            self.assertFalse(port.drive.flags.writeable)
            plus, minus = port.legs(body=2)
            for (body, section), sign in ((plus, 1), (minus, -1)):
                self.assertEqual(body, 2)
                i = np.flatnonzero(t.section == section)[0]
                self.assertAlmostEqual(t.origin[i, 1], sign * spacing / 2)
                self.assertAlmostEqual(t.tangent[i, 2], sign)
        with self.assertRaisesRegex(ValueError, "drive_span"):
            antenna(0.029, drive_span=0.020)
        # Decimal dimensions leave a fractional ulp at exact equality.
        self.assertEqual(
            antenna(0.030, drive_span=0.020).surface.panels, antenna(0.030).surface.panels
        )

    def test_sloping_line_with_unequal_arms(self):
        # A 3:4:5 slope turns through 126.87 and 53.13 degrees. Tangent
        # setbacks at the two upper bends are twice and half the radius.
        port = antenna(minus_tip=(-1, -0.025, 5), plus_tip=(8, 0.025, 5), line_vector=(3, 0, 4))
        tube = port.surface
        a = np.flatnonzero(tube.curvature.any(axis=1))
        np.testing.assert_allclose(tube.origin[a[0]], (2.980, -0.025, 5))
        np.testing.assert_allclose(tube.frame(a[-1], 1)[0], (3.005, 0.025, 5))
        np.testing.assert_allclose(tube.frame(-1, 1)[0], (8, 0.025, 5))
        for leg, sign in zip(port.legs(), (1, -1), strict=True):
            i = np.flatnonzero(tube.section == leg[1])[0]
            np.testing.assert_allclose(tube.tangent[i], np.array([0.6, 0, 0.8]) * sign)

    def test_rotation_and_translation_preserve_the_requested_drive(self):
        rotation = np.array([[2, -2, 1], [1, 2, 2], [-2, -1, 2]]) / 3
        offset = np.array([100, 200, -50])

        def moved(points):
            return np.asarray(points) @ rotation.T + offset

        original = antenna(drive_span=0.040)
        shifted = antenna(
            minus_tip=moved((-10, -0.025, 15)),
            plus_tip=moved((10, 0.025, 15)),
            feed=moved([[0, -0.025, 1], [0, 0.025, 1]]),
            line_vector=rotation @ [0, 0, 14],
            drive_span=0.040,
        )
        np.testing.assert_allclose(
            shifted.surface.origin, moved(original.surface.origin), rtol=0, atol=1e-12
        )
        np.testing.assert_allclose(shifted.drive, original.drive, rtol=1e-12, atol=0)

    def test_aligning_a_partial_jacket_preserves_leg_selection(self):
        port = antenna(drive_span=0.020)
        cut = align_jacket(port, Jacket(0.0015, 2.3, intervals=((0.13, 15.75),)))
        self.assertIsInstance(cut, LadderFedDoublet)
        self.assertGreater(cut.surface.panels, port.surface.panels)
        self.assertEqual(cut.legs(), port.legs())
        self.assertAlmostEqual(cut.drive @ cut.surface.length, 1)
        for body in (-1, True, 0.2):
            with self.assertRaisesRegex(ValueError, "body"):
                port.legs(body=body)

    def test_reject_unphysical_inputs_and_live_geometry(self):
        for change, message in (
            (dict(arm_panels=5), "even"),
            (dict(lead_panels=0), "lead_panels"),
            (dict(feed=(0, 1, 2)), "corners"),
            (dict(line_vector=(0, 1, 14)), "perpendicular"),
            (dict(line_vector=(0, 0, 0)), "line_vector"),
            (dict(minus_tip=(0, -0.025, 20)), "turn"),
            (dict(plus_tip=(0.005, 0.025, 15)), "arm too short"),
            (dict(arm_bend_radius=0.001), "bend radius"),
            (dict(feed_bend_radius=0.025), "separation"),
            (dict(drive_span=0), "drive_span"),
            (dict(drive_span=torch.tensor(0.01, requires_grad=True)), "fixed"),
            (dict(line_vector=(0, 0, torch.tensor(14.0, requires_grad=True))), "fixed"),
        ):
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, message):
                antenna(**change)
        with self.assertRaisesRegex(ValueError, "line too short"):
            antenna(
                minus_tip=(-10, -0.025, 1.01), plus_tip=(10, 0.025, 1.01), line_vector=(0, 0, 0.01)
            )


class DoubletSolve(unittest.TestCase):
    def test_jacketed_pair_above_soil_next_to_a_wall(self):
        # A deliberately small mesh exercises the interface and signed derivative.
        port = ladder_fed_doublet(
            (-0.18, -0.015, 0.4),
            (0.18, 0.015, 0.4),
            feed=((0, -0.015, 0.2), (0, 0.015, 0.2)),
            line_vector=(0, 0, 0.2),
            radius=0.0005,
            arm_bend_radius=0.01,
            feed_bend_radius=0.005,
            arm_panels=4,
            line_panels=4,
            bend_panels=1,
            drive_panels=2,
            grading=2,
            m=0,
        )
        ground = Soil(epsilon_r=13, conductivity_s_per_m=0.005)
        wall = box((0, 0.07, 0.3), (0.1, 0.02, 0.16), (2, 1, 2))
        site = DefaultSolver().prepare_surfaces(
            port, frequency_hz=300e6, ground=ground, solid=wall, order=6
        )
        cover = Jacket(0.00075, 2.3 - 0.01j)
        motion = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)

        def loaded(dy):
            return site.solve(jacket=cover, epsilon_r=4 - 0.2j, shifts=((0, 0, 0), (0, dy, 0)))

        def common_fraction(solution):
            pair = pair_currents(solution, *port.legs(), [0.3], direction=(0, 0, 1))
            return (pair.common / pair.differential).abs().item()

        state = loaded(motion)
        self.assertLess(common_fraction(site.without_solid().solve(jacket=cover)), 1e-8)
        self.assertGreater(common_fraction(state), 1e-4)
        self.assertGreater(state.accepted_power.item(), 0)
        (slope,) = torch.autograd.grad(state.impedance.imag, motion)
        h = 1e-5
        delta = (loaded(h).impedance.imag - loaded(-h).impedance.imag) / (2 * h)
        self.assertGreater(abs(slope.item()), 0)
        torch.testing.assert_close(slope, delta, rtol=1e-5, atol=1e-7)
