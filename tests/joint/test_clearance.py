"""Air clearances use the whole curved surface, independently of quadrature."""

from unittest import TestCase
from unittest.mock import patch

import numpy as np

from antsolve import DefaultSolver
from antsolve.solvers.joint import TubePath, cube, round_dipole, sheet, surface
from antsolve.solvers.joint.clearance import check_box, check_surface

ZERO = (0, 0, 0)


def horizontal(z):
    return surface([(-1, -1, z), (1, -1, z), (1, 1, z), (-1, 1, z)], [(0, 1, 2), (2, 3, 0)])


class Clearance(TestCase):
    def test_open_rim_and_parallel_and_face_interior(self):
        tube = TubePath((0, 0, -0.1), (0, 0, 1)).line(0.2, 2).tube(0.01)
        for z in (0, 0.1, -0.1):
            with self.assertRaisesRegex(ValueError, "touch|intersect"):
                check_surface(tube, horizontal(z), (0.3, 0, 0))
        check_surface(tube, horizontal(0.100001), (0.1, 0, 0))
        plate = sheet(ZERO, 1, 1)
        with self.assertRaisesRegex(ValueError, "touch"):
            check_surface(tube, plate, (0.01, 0, 0))
        check_surface(tube, plate, (0.010001, 0, 0))
        with self.assertRaisesRegex(ValueError, "inside"):
            check_surface(tube, cube(ZERO, 0.25, 1), ZERO, closed=True)
        check_box(tube, ZERO, 0.12)
        with self.assertRaisesRegex(ValueError, "touch|intersect"):
            check_box(tube, (0, 0.02, 0), 0.06)

    def test_unsigned_translation_and_fixed_inputs(self):
        tube = TubePath((-2, 0, -1), (0, 0, 1)).line(2, 3).tube(0.1)
        for dtype in (float, np.uint64):
            with self.assertRaisesRegex(ValueError, "touch"):
                check_box(tube, np.array([2, 0, 0], dtype=dtype), 0.5)
        with self.assertRaisesRegex(ValueError, "boolean"):
            check_box(tube, (True, 0, 0), 0.5)
        with self.assertRaisesRegex(ValueError, "boolean"):
            check_box(tube, ZERO, True)
        with self.assertRaisesRegex(ValueError, "boolean"):
            check_surface(tube, horizontal(2), ZERO, closed=0)

    def test_sheet_parallel_to_turn(self):
        tube = TubePath((1, 0, 0), (0, 1, 0), (0, 0, 1)).arc(1, (-1, 0, 0), 1).tube(0.01)
        plate = horizontal(0)
        with patch("antsolve.solvers.joint.clearance._overlap", side_effect=AssertionError):
            # A positive gap should resolve for the whole arc, even when
            # the radial sagitta dwarfs this out-of-plane separation.
            for sign in (-1, 1):
                check_surface(tube, plate, (0, 0, sign * (0.01 + 1e-8)))
        with self.assertRaisesRegex(ValueError, "touch"):
            check_surface(tube, plate, (0, 0, 0.01))

    def test_interior_of_arc(self):
        tube = TubePath((1, 0, 0), (0, 1, 0)).arc(1, (-1, 0, 0), 1).tube(0.01)
        # A tangent square halfway round the bend, entirely clear of
        # both rims and of a straight cylinder between them.
        q = np.array([1, 1, 0]) / np.sqrt(2)
        r = np.array([-1, 1, 0]) / np.sqrt(2)
        tile = surface(
            [x * r + [0, 0, z] for x, z in ((-0.1, -0.1), (0.1, -0.1), (0.1, 0.1), (-0.1, 0.1))],
            [(0, 1, 2), (2, 3, 0)],
        )
        for distance in (0.989, 0.99, 1, 1.01):
            with self.assertRaisesRegex(ValueError, "touch"):
                check_surface(tube, tile, distance * q)
        for distance in (0.98, 1.011):
            check_surface(tube, tile, distance * q)

    def test_closed_nesting_and_early_rejection(self):
        port = round_dipole((0, 0, -0.1), (0, 0, 0.1), 0.001, 0.02, arm=3)
        small = cube((0.1, 0, 0), 0.02, 1)
        large = cube((0.1, 0, 0), 0.06, 1)
        with patch("antsolve.solvers.joint.curved.matrix", side_effect=AssertionError):
            for bodies in ((large, small), (small, large)):
                with self.assertRaisesRegex(ValueError, "nested|inside"):
                    DefaultSolver().solve_surfaces(port, frequency_hz=1e8, solids=bodies, epsilon_r=(2, 3))
            with self.assertRaisesRegex(ValueError, "touch"):
                DefaultSolver().solve_surfaces(
                    port, frequency_hz=1e8, solid=small, epsilon_r=2, shifts=(ZERO, (-0.09, 0, 0))
                )
