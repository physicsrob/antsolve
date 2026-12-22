"""Contact tests at the outer radius, independent of the current discretization."""

from unittest import TestCase

import numpy as np
import torch

from antsolve.solvers.joint import TubePath, cube, sheet
from antsolve.solvers.joint._envelope import check, check_points, outer
from antsolve.solvers.joint.clearance import check_box

ZERO, X, Y, Z = np.zeros(3), *np.eye(3)
A, B = 0.001, 0.0015


class Envelope(TestCase):
    def test_regular_bends_and_nonlocal_contact(self):
        tight = TubePath(ZERO, X).arc(B, Y, 1).tube(A)
        with self.assertRaisesRegex(ValueError, "bend radius"):
            check((tight,), (), (ZERO,), (B,))

        # A returning tip meets the middle of the first line. Every local
        # bend radius exceeds even the outer diameter.
        path = TubePath(ZERO, X).line(0.1, 2).arc(0.01, Y, 1).arc(0.01, -X, 1)
        tube = path.line(0.05, 1).arc(0.01, -Y, 1).line(0.01 - B, 1).tube(A)
        check((tube,), (), (ZERO,), (B - 1e-6,))
        with self.assertRaisesRegex(ValueError, "clearance"):
            check((tube,), (), (ZERO,), (B,))

    def test_coated_and_bare_neighbors_in_either_order(self):
        tube = TubePath(ZERO, Z).line(0.02, 1).tube(A)
        radius = torch.tensor(B, dtype=torch.float64, requires_grad=True)
        for radii, gap in (((None, radius), A + B), ((radius, None), A + B), ((B, B), 2 * B)):
            check((tube, tube), (), (Z, Z + (gap + 1e-6) * Y), radii)
            with self.assertRaisesRegex(ValueError, "clearance"):
                check((tube, tube), (), (Z, Z + gap * Y), radii)
        # End faces are flush even at a gap much smaller than the jacket thickness.
        check((tube, tube), (), (ZERO, 0.020001 * Z), (B, B))
        self.assertEqual(tube.a, A)
        self.assertIs(outer(tube, None), tube)

    def test_sheet_solid_and_flux_box(self):
        tube = TubePath(-0.01 * Z, Z).line(0.02, 2).tube(A)
        plate = sheet(ZERO, 0.2, 1)
        wall = cube(0.1 * X, 0.2, 1)
        for gap in (B, B - 1e-4):
            with self.assertRaisesRegex(ValueError, "touch"):
                check((plate, tube), (), (ZERO, gap * X), (None, B))
            with self.assertRaisesRegex(ValueError, "touch"):
                check((tube,), (wall,), (X, (1 + gap) * X), (B,))
            with self.assertRaisesRegex(ValueError, "touch"):
                check_box(outer(tube, B), (0.1 - gap) * X, 0.1)
        check((plate, tube), (), (ZERO, (B + 1e-6) * X), (None, B))
        check((tube,), (wall,), (X, (1 + B + 1e-6) * X), (B,))
        with self.assertRaisesRegex(ValueError, "inside"):
            check((tube,), (wall,), (ZERO, -0.1 * X), (B,))

    def test_lowest_point_between_arc_ends(self):
        r = 0.02
        d = r / np.sqrt(2)
        tube = TubePath((-d, 0, r - d), X - Z).arc(r, X + Z, 1).tube(A)
        check((tube,), (), ((B + 1e-6) * Z,), (B,), ground=True)
        with self.assertRaisesRegex(ValueError, "ground"):
            check((tube,), (), (B * Z,), (B,), ground=True)

    def test_probes_in_bends_bore_and_flush_ends(self):
        r = 0.02
        tube = TubePath(r * X, Y, Z).arc(r, -X, 1).line(r, 2).tube(A)
        radial = np.cos(0.67) * X + np.sin(0.67) * Y
        for direction in (radial, -radial, Z, (Z - radial) / np.sqrt(2)):
            for rho in (A, (A + B) / 2, B):
                with self.assertRaisesRegex(ValueError, "jacket"):
                    check_points(tube, B, np.array([r * radial + rho * direction]))
            for rho in (0, A - 1e-6, B + 1e-6):
                check_points(tube, B, np.array([r * radial + rho * direction]))
        for center, out in ((r * X, -Y), (r * (Y - X), -X)):
            with self.assertRaisesRegex(ValueError, "jacket"):
                check_points(tube, B, np.array([ZERO, center + B * Z]))
            check_points(tube, B, np.array([center, center + B * Z + 1e-6 * out]))

    def test_inner_rim_of_tight_arc(self):
        # An unresolved offset from the end plane can amplify into a large
        # angular error near the center of curvature.
        r = B + 1e-10
        tube = TubePath(ZERO, X).arc(r, Y, 1).tube(A)
        rim = (r - B) * X + r * Y
        with self.assertRaisesRegex(ValueError, "jacket"):
            check_points(tube, B, np.array([rim + 2e-17 * Y]))
        check_points(tube, B, np.array([rim + 1e-8 * Y]))
