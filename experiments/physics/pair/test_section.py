"""Small disproof cases for the angular reduction, independent of NEC executables."""

import unittest
from math import acosh, cos, pi, sin, sqrt, tanh

import numpy as np
import torch

from .diagnostics import diagnostics
from .reference import common_moments, exact, sampled
from .section import ETA, solve
from .study import ALL, EDGE, errors, geometry, measure, reference, remote


class SectionTests(unittest.TestCase):
    def test_uniform_and_one_harmonic(self):
        x = 1.1
        args = geometry(x, "pair")
        h = 0.5 / x
        t = h / (1 - h**2)
        z0 = ETA / pi * np.log(2 * x)
        self.assertAlmostEqual(float(solve(*args, 0).z), z0)
        first = solve(*args, 1)
        self.assertAlmostEqual(float(first.z), z0 - ETA / pi * h * t)
        self.assertAlmostEqual(float(first.profile(0, pi)), 1 - 2 * t)
        self.assertLess(float(first.profile(0, pi)), 0)

    def test_live_gap_profile_and_slopes(self):
        for x in (5.0, 2.0, 1.1, 1.01, 1.001, 1.000001, 1.00000001):
            with self.subTest(x=x):
                val, result = measure(x, "pair", 1, EDGE)
                np.testing.assert_array_less(abs(errors(val, exact(x))), 2e-8)
                peak = sqrt((x + 1) / (x - 1))
                f = result.profile(0, [0.0, pi]).detach().numpy()
                np.testing.assert_allclose(f, [peak, 1 / peak], rtol=1e-7)
                self.assertLess(result.condition()[-1], 45)
        frozen, _ = measure(1.1, "pair", 1, EDGE, frozen=True)
        self.assertAlmostEqual(frozen.dz, exact(1.1).dz)
        self.assertGreater(abs(errors(frozen, exact(1.1))[3]), 0.09)

    def test_rotated_unequal_pair_and_physical_spacing(self):
        a, b, d, angle = 0.0012, 0.0008, 0.00207, 0.713
        spacing = torch.tensor(d, dtype=torch.float64, requires_grad=True)
        offset = 0.002 + 0.005j
        axis = complex(cos(angle), sin(angle))
        half = 0.5 * spacing * axis
        s = solve(torch.stack([offset - half, offset + half]), [a, b], [1, -1], 1, EDGE)
        u = (d**2 - a**2 - b**2) / (2 * a * b)
        xi = [acosh((d**2 + r**2 - other**2) / (2 * d * r)) for r, other in ((a, b), (b, a))]
        ref_loss = (1 / (a * tanh(xi[0])) + 1 / (b * tanh(xi[1]))) / (1 / a + 1 / b)
        np.testing.assert_allclose(s.z.item(), ETA / (2 * pi) * acosh(u), rtol=1e-12)
        np.testing.assert_allclose(s.loss.item(), ref_loss, rtol=1e-12)
        dz = torch.autograd.grad(s.z, spacing)[0]
        expected = ETA / (2 * pi) * d / (a * b * sqrt(u**2 - 1))
        np.testing.assert_allclose(dz.item(), expected, rtol=1e-12)

    def test_remote_return_common_mode(self):
        # The distant return makes this a neutral physical section. A resolved
        # ordinary Fourier solve tests the Kelvin series without any gap modes.
        x = 1.1
        full = solve([-x, x, 1e6j], [1, 1, 1], [1, 1, -2], 48)
        cosine = full.coefficients[0].numpy()[1::2]
        np.testing.assert_allclose(cosine, common_moments(x, 48), atol=5e-11)
        loss, shape_error, _ = remote(x, 0, 48)
        self.assertLess(shape_error, 1e-9)
        self.assertAlmostEqual(loss, 1.299313255, places=8)
        self.assertLess(remote(5.0, 0, 48)[2][2], 1.1)

    def test_mixed_nearby_conductors(self):
        for case, edges in (("return", EDGE), ("guard", EDGE), ("triangle", ALL)):
            with self.subTest(case=case):
                x = 1.01
                ref = reference(case, x)
                val, result = measure(x, case, 4, edges, common_images=48)
                np.testing.assert_array_less(abs(errors(val, ref)), [0.001, 0.001, 0.005, 0.005])
                self.assertLess(result.condition()[2], 10.0)

    def test_moving_basis_derivative(self):
        x = 1.01
        val, _ = measure(x, "triangle", 4, ALL, common_images=48)
        step = 2e-6

        def run(u):
            r = solve(*geometry(u, "triangle"), 4, ALL, common_images=48)
            return np.array([r.z.item(), r.loss.item()])

        centered = (run(x + step) - run(x - step)) / (2 * step)
        np.testing.assert_allclose([val.dz, val.dloss], centered, rtol=1e-6)

    def test_reciprocity_and_rigid_motion(self):
        centers, radii, i = geometry(1.1, "guard")
        j = geometry(1.1, "return")[2]
        a = solve(centers, radii, i, 2, ALL)
        b = solve(centers, radii, j, 2, ALL)
        self.assertAlmostEqual(j @ a.volts.numpy(), i @ b.volts.numpy(), places=9)
        transformed = 2.3 * np.exp(0.713j) * np.array(centers) + 0.2j
        other = solve(transformed, 2.3 * np.array(radii), i, 2, ALL)
        np.testing.assert_allclose([other.z, other.loss], [a.z, a.loss], rtol=1e-10)

    def test_pressure_and_local_boundary_residual(self):
        ref = exact(1.01)
        _, live = measure(1.01, "pair", 1, EDGE)
        residual, pressure = diagnostics(live)
        self.assertLess(residual, 1e-12)
        self.assertAlmostEqual(pressure, ref.dz)
        values, low = measure(1.01, "pair", 8)
        residual, pressure = diagnostics(low)
        self.assertGreater(residual, 0.07)
        self.assertLess(abs(pressure / values.dz - 1), 0.02)
        self.assertGreater(abs(values.dz / ref.dz - 1), 0.20)

    def test_sampled_reference(self):
        x = 1.1
        z, loss, profiles = sampled(*geometry(x, "pair"), count=127)
        ref = exact(x)
        np.testing.assert_allclose([z, loss], [ref.z, ref.loss], rtol=1e-10)
        self.assertAlmostEqual(profiles[0, 0], sqrt((x + 1) / (x - 1)), places=8)

    def test_invalid_geometry_or_drive(self):
        with self.assertRaises(ValueError):
            solve([-1, 1], [1, 1], [1, -1], 1, EDGE)
        with self.assertRaises(ValueError):
            solve([-2, 2], [1, 1], [1, 1])
        with self.assertRaises(ValueError):
            solve([-2, 2], [1, 0.5], [1, -1], 1, EDGE, common_images=8)
        with self.assertRaises(ValueError):
            solve([-5, 5], [1, 1], [1, -1], 8, EDGE)


if __name__ == "__main__":
    unittest.main()
