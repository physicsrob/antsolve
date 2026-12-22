"""Conformal dielectrics with exposed metal and radial air layers."""

from math import pi
from unittest import TestCase

import numpy as np
import torch

from necneo.solvers.joint import Jacket, Port, TubePath, _coverage, align_jacket
from tests.joint.test_jacket import A, B, EPS, bent


class CoverageGeometry(TestCase):
    def test_two_cuts_in_one_bend_and_one_in_the_driven_span(self):
        # On this asymmetric path the arclength midpoint is in the arc.
        path = TubePath((0, 0, 0), (1, 0, 0))
        path.line(0.09, 1, drive=True).arc(0.04, (0, 1, 0), 1).line(0.07, 2)
        port = path.port(A)
        g = port.surface
        spec = Jacket(B, EPS, start=0.008, end=0.05)
        other = Port(g, np.arange(g.panels, dtype=float))
        left, right = align_jacket((port, other), spec)
        tube = left.surface
        self.assertIs(tube, right.surface)
        self.assertEqual(tube.panels, g.panels + 4)
        self.assertEqual(tube.m, g.m)
        length = 0.16 + 0.02 * pi
        self.assertAlmostEqual(sum(tube.length), length)
        self.assertAlmostEqual(tube.length @ left.drive, 1)
        self.assertAlmostEqual(tube.length @ right.drive, g.length @ other.drive)
        edges, spans, missing = _coverage._cuts(tube, spec)
        self.assertFalse(missing)
        np.testing.assert_allclose(
            edges[np.asarray(spans)] - length / 2, [[-0.05, -0.008], [0.008, 0.05]]
        )
        for x, y in zip(tube.frame(-1, 1), g.frame(-1, 1), strict=True):
            np.testing.assert_allclose(x, y, atol=1e-15)
        self.assertEqual(align_jacket(tube, spec).panels, tube.panels)
        self.assertEqual(align_jacket(port, spec).surface.panels, tube.panels)
        self.assertFalse(tube.length.flags.writeable)
        self.assertFalse(left.drive.flags.writeable)

    def test_four_cuts_in_one_panel(self):
        tube = TubePath((0, 0, 0), (0, 0, 1)).line(0.1, 1).tube(A)
        coat = Jacket(B, EPS, start=0.02, end=0.04)
        actual = align_jacket(tube, coat)
        np.testing.assert_allclose(actual.length, [0.01, 0.02, 0.04, 0.02, 0.01])

    def test_invalid_physical_cuts(self):
        port = bent()
        for spec in (
            Jacket(B, EPS, start=-0.1),
            Jacket(B, EPS, end=0.5),
            Jacket(B, EPS, start=0.2, end=0.1),
            Jacket(B, EPS, start=1e-18),
            Jacket(B, EPS, end=[0.1]),
            Jacket(B, EPS, start=torch.tensor(0.2, requires_grad=True)),
        ):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                align_jacket(port, spec)
        with self.assertRaisesRegex(ValueError, "share"):
            align_jacket((port, bent()), Jacket(B, EPS))
