"""Finite-ground reflection must preserve independent PyTorch batch axes."""

import itertools
import unittest

import torch

from antsolve import parse_program
from antsolve.compat import simulate, wire_plan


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

    def test_shared_parameter_gradients_sum_over_independent_design_axes(self):
        # Include noncontiguous tensors and equal-size axes. Using a separate
        # weight for every output makes swapping two axes detectable.
        p = _plan(SOIL)
        rng = torch.Generator().manual_seed(39278)

        def values(*shape):
            return torch.rand(*shape, generator=rng, dtype=torch.float64)

        starts = (p.starts[..., None] + 0.005 * values(1, 3, 3)).movedim(-1, 0)
        ends = (p.ends[..., None] + 0.01 * values(1, 3, 3)).movedim(-1, 0)
        radii = p.radius * (0.8 + 0.3 * values(3, 1))
        mhz = p.starts.new_tensor([260.1, 302.5])
        loads = (values(p.n, 2) + 1j * values(p.n, 2)).T
        drives = p.voltage * (values(2, 1) + 1j * values(2, 1))
        theta = values(2, 3, 4).transpose(0, 1)
        phi = values(4, 2).T
        inputs = (starts, ends, radii, mhz, loads, drives, theta, phi)
        for x in inputs:
            x.requires_grad_()

        def response(begin, end, radius, f, load, drive, t, q, tile=None):
            g = p.geometry(starts=begin, ends=end, radii=radius, frequency_hz=f * 1e6)
            abc = p.solve(g, voltage=drive, loads=load, tile=tile)[-1]
            et, ep = p.field(g, abc, t, q)
            return torch.cat((et, ep, abc[0] + abc[2]), dim=-1)

        batch = response(
            starts[:, None],
            ends[:, None],
            radii[:, None],
            mhz,
            loads[:, None, None, None],
            drives[:, None, None],
            theta,
            phi,
            tile=3,
        )
        self.assertEqual(batch.shape, (2, 2, 3, 2, 8 + p.n))
        weight = values(*batch.shape) + 1j * values(*batch.shape)
        actual = torch.autograd.grad((weight * batch).real.sum(), inputs)
        separate = []
        for i, j, k, m in itertools.product(range(2), range(2), range(3), range(2)):
            one = response(
                starts[k], ends[k], radii[k], mhz[m], loads[i], drives[j], theta[k, m], phi[m]
            )
            torch.testing.assert_close(batch[i, j, k, m], one)
            separate.append((weight[i, j, k, m] * one).real.sum())
        expected = torch.autograd.grad(sum(separate), inputs)
        torch.testing.assert_close(actual, expected, rtol=5e-9, atol=1e-10)
