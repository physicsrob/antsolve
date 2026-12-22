"""Offline GFLD/GWAVE controls, wavelengths and current normalization."""

import unittest

import torch

from antsolve.kernels import Plan
from antsolve.kernels.ground_wave import field
from antsolve.model import Model, Wire

SLOPE = Wire(1, 9, (-0.125, -0.25, 0.625), (0.625, 0.25, 1.125), 0.002)
MEDIA = {
    "free": (-1, 13.0, 0.005),
    "perfect": (1, 13.0, 0.005),
    "weak": (0, 3.99, 0.0),
    "threshold": (0, 4.0, 0.0),
    "soil": (0, 13.0, 0.005),
    "sommerfeld": (2, 13.0, 0.005),
}


def control(name):
    if name == "test299":
        wire = Wire(1, 299, (-139.0, 0.0, 6.0), (139.0, 0.0, 6.0), 0.001)
        return Model((wire,), ((1, 150, 1.0),), 0.54, 1)
    if name == "guide03":
        wire = Wire(0, 9, (0.0, 0.0, 2.0), (0.0, 0.0, 7.0), 0.3)
        return Model((wire,), ((0, 5, 1.0),), 30.0, 0, ek=True, soil=(6.0, 0.001))
    ground, eps, sigma = MEDIA[name]
    return Model((SLOPE,), ((1, 5, 1.0),), 149.9, ground, soil=(eps, sigma))


def solution(name):
    plan = Plan(control(name))
    geom = plan.geometry()
    return plan, geom, plan.solve(geom)[-1]


class GroundWaveTests(unittest.TestCase):
    # Complex checkpoints captured before CANG and the E11.4/F7.2 print
    # formats in RDPAT. The trace test regenerates all controls.
    def assert_fields(self, observed, expected, rtol=1e-10):
        actual = torch.stack(observed, dim=-1)
        reference = torch.tensor(expected, dtype=torch.complex128)
        torch.testing.assert_close(actual, reference, rtol=rtol, atol=0)

    def test_public_test299(self):
        self.assert_fields(
            field(*solution("test299"), 1000, 0, 1.5),
            [1.2278311886556384e-9 - 3.7560950659495965e-10j, 0j, 0j],
            rtol=2e-6,
        )

    def test_guide03_vertical(self):
        self.assert_fields(
            field(*solution("guide03"), 100000, 0, [1, 19]),
            [
                [
                    -1.8891391976762223e-9 + 1.473143701836896e-9j,
                    0j,
                    5.921045749353477e-10 - 6.229353403863592e-10j,
                ],
                [
                    -8.485531369243632e-9 - 5.198126329675793e-9j,
                    0j,
                    5.908312838196802e-10 - 6.229609385357794e-10j,
                ],
            ],
        )

    def test_sloping_dipole_and_horizontal_axis(self):
        # The second coordinate lies exactly above the center segment.
        self.assert_fields(
            field(*solution("soil"), [3, 0.25], [0.2617993878, 0], [0.5, 1.5]),
            [
                [
                    -0.10103199857534996 - 0.07530006924538762j,
                    -0.012191959217352237 + 0.0413478904823298j,
                    -0.021335416201395282 + 0.028835852308477124j,
                ],
                [
                    0.3394532947348117 + 0.39977768191516644j,
                    0.1985126509652113 + 0.2783427570111585j,
                    -0.2255124702971005 + 0.1409849802545884j,
                ],
            ],
        )
        self.assert_fields(
            field(*solution("sommerfeld"), 3, 0.2617993878, 0.5),
            [
                -0.101523587329072 - 0.07493611814266181j,
                -0.012017446474655833 + 0.04146272722163077j,
                -0.021232333181917685 + 0.02897548547558957j,
            ],
        )

    def test_strict_branch_thresholds(self):
        # At 149.9 MHz the wavelength is exactly two metres. At z = 0
        # the last column has range exactly 1e5 wavelengths, at z = 2
        # it exceeds that distance even though rho is unchanged.
        args = ([3, 200000], 0.57595865316, [[0], [2]])
        er = field(*solution("threshold"), *args)[2]
        self.assertEqual(er.shape, (2, 2))
        self.assertEqual((er == 0).tolist(), [[False, False], [False, True]])
        for name in ("free", "perfect", "weak"):
            with self.subTest(name=name):
                self.assertTrue((field(*solution(name), *args)[2] == 0).all())

    def test_singularities(self):
        values = solution("soil")
        with self.assertRaisesRegex(ValueError, "segment center"):
            field(*values, 0.25, 0, 0.875)
        with self.assertRaisesRegex(ValueError, "zero observation range"):
            field(*values, 0, 0, 0)

    def test_position_gradient(self):
        values = solution("soil")
        point = torch.tensor([3.0, 0.23, 0.49], dtype=torch.float64, requires_grad=True)
        self.assertTrue(torch.autograd.gradcheck(lambda p: field(*values, *p), point))
