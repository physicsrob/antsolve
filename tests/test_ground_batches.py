"""Finite-ground reflection must preserve independent PyTorch batch axes."""

import unittest

import torch

from necneo import parse_program, simulate, wire_plan


def _plan(ground):
    deck = f"""CE
GW 1 7 -.2 .1 .18 .23 .1 .26 .001
GE 1
{ground}
EX 0 1 4 0 1
XQ
EN
"""
    return wire_plan(parse_program(deck))


SOIL = "GN 0 0 0 0 8 .12"
SCREEN = "GN 0 32 0 0 8 .12 .2 .001"
FREQUENCIES = (120e6, 350e6)


class GroundBatches(unittest.TestCase):
    def test_length_gradient_matches_separately_parsed_dipoles(self):
        def deck(length, mhz):
            return f"""CE Horizontal dipole over lossy ground
GW 1 11 {-length/2:.9f} 0 .30 {length/2:.9f} 0 .30 .001
GE 1
GN 0 0 0 0 13 .005
FR 0 1 0 0 {mhz}
EX 0 1 6 0 1
XQ
EN
"""

        def objective(length):
            z = [simulate(deck(length, mhz)).results[0].impedances[0] for mhz in (290, 300)]
            return sum(abs((v - 50) / (v + 50)) ** 2 for v in z) / len(z)

        plan = wire_plan(parse_program(deck(0.5, 300)))
        length = torch.tensor([0.46, 0.48, 0.50], dtype=torch.float64, requires_grad=True)
        mid = (plan.starts + plan.ends) / 2
        offset = length[:, None, None, None] * plan.starts.new_tensor([0.5, 0, 0])
        g = plan.geometry(starts=mid - offset, ends=mid + offset, frequency_hz=[290e6, 300e6])
        *_, (a, _, c) = plan.solve(g)
        z = 1 / (a + c)[..., plan.feeds[0]]
        self.assertEqual(z.shape, (3, 2))
        reflected = abs((z - 50) / (z + 50)) ** 2
        (slope,) = torch.autograd.grad(reflected.mean(dim=1).sum(), length)
        h = 1e-6
        for x, derivative in zip(length.tolist(), slope.tolist(), strict=True):
            expected = (objective(x + h) - objective(x - h)) / (2 * h)
            self.assertAlmostEqual(derivative, expected, delta=1e-6)

    def test_geometry_by_frequency_matches_individual_matrices_and_currents(self):
        # With two geometries a misplaced axis silently uses the wrong
        # frequency. With three, the same bug causes a broadcast failure.
        for ground in (SOIL, SCREEN):
            p = _plan(ground)
            for count in (2, 3):
                with self.subTest(ground=ground, count=count):
                    scale = p.ends.new_tensor([1.0, 1.08, 0.93])[:count]
                    ends = p.ends * scale[:, None, None, None]
                    g = p.geometry(ends=ends, frequency_hz=FREQUENCIES)
                    matrix, _, _, abc = p.solve(g, tile=3)
                    self.assertEqual(matrix.shape, (count, 2, p.n, p.n))
                    for i in range(count):
                        for j, freq in enumerate(FREQUENCIES):
                            one = p.geometry(ends=ends[i, 0], frequency_hz=freq)
                            expected, _, _, coefficients = p.solve(one)
                            torch.testing.assert_close(matrix[i, j], expected)
                            torch.testing.assert_close(tuple(x[i, j] for x in abc), coefficients)

    def test_angle_batches_at_multiple_frequencies_match_single_directions(self):
        for ground, mode in ((SOIL, 0), (SCREEN, 0), (SCREEN, 4)):
            p = _plan(ground)
            g = p.geometry(frequency_hz=FREQUENCIES)
            abc = p.solve(g)[-1]
            for count in (2, 3):
                with self.subTest(ground=ground, mode=mode, count=count):
                    theta = p.ends.new_tensor([0.21, 0.82, 0.48])[:count, None, None]
                    field = p.field(g, abc, theta, 0.1, mode=mode)
                    self.assertEqual(field[0].shape, (count, 2, 1))
                    for j, freq in enumerate(FREQUENCIES):
                        one = p.geometry(frequency_hz=freq)
                        currents = p.solve(one)[-1]
                        for i in range(count):
                            expected = p.field(one, currents, theta[i, 0, 0], 0.1, mode=mode)
                            torch.testing.assert_close(tuple(x[i, j] for x in field), expected)

    def test_sommerfeld_requires_one_fixed_frequency(self):
        p = _plan("GN 2 0 0 0 8 .12")
        with self.assertRaisesRegex(ValueError, "fixed frequency"):
            p.geometry(frequency_hz=FREQUENCIES)
