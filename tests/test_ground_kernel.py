"""GN 2 wire regressions from the unrounded 1981 NEC-2 diagnostic build."""

from dataclasses import replace
from types import SimpleNamespace
import unittest

import numpy as np
import torch

from antsolve import Model, Wire
from antsolve.kernels import Plan, fields
from antsolve.kernels.somnec import generate


def oblique():
    """EK pair at one metre wavelength, crossing the SFLDS branch boundary."""
    wires = (
        Wire(1, 11, (-0.19, -0.14, 0.13), (0.17, 0.13, 0.32), 0.004),
        Wire(2, 9, (-0.16, 0.28, 0.64), (0.19, 0.34, 0.95), 0.004),
    )
    return Model(wires, ((1, 6, 1.0),), 299.8, 2, ek=True)


def impedance(plan, abc):
    (feed,) = plan.feeds
    return plan.voltage[feed] / (abc[0] + abc[2])[..., feed]


class GroundKernelTests(unittest.TestCase):
    def test_heights(self):
        # Fixed-column wire heights in metres. Unit 96, R+jX in ohms.
        # This sweep includes all three interpolation regions and GWAVE.
        pins = (
            (0.838589196, 77.544680384507 + 9.790949897286j),
            (2.09647299, 54.452375968019 - 17.574466863805j),
            (4.19294598, 50.190665565884 - 15.225381277353j),
            (6.28941897, 58.952663377833 - 10.204230782105j),
            (10.482365, 79.259581747829 - 17.145664029544j),
            (14.6753109, 81.895940789971 - 34.990621366220j),
            (20.9647299, 62.478558373789 - 41.115131265831j),
        )
        for h, expected in pins:
            with self.subTest(h=h):
                wire = Wire(1, 21, (-10, 0, h), (10, 0, h), 0.001)
                p = Plan(Model((wire,), ((1, 11, 1.0),), 7.15, 2))
                self.assertLess(abs(impedance(p, p.solve()[-1]).item() - expected), 1e-6)

    def test_vertical_ek(self):
        # NEC manual example 3 with GN 2. All rays lie on the image axis.
        wire = Wire(1, 9, (0, 0, 2), (0, 0, 7), 0.3)
        p = Plan(Model((wire,), ((1, 5, 1.0),), 30.0, 2, ek=True, soil=(6.0, 0.001)))
        z = impedance(p, p.solve()[-1]).item()
        self.assertLess(abs(z - (110.247373831646 + 12.112292376712j)), 1e-6)

    def test_oblique_ek_interactions_and_pattern(self):
        p = Plan(oblique())
        g = p.geometry()
        # Unit 90, constant, sine and cosine responses. Pick off-diagonal
        # entries to avoid burying image errors in large self terms.
        rows = [11, 18]
        cols = [0, 1]
        direct = torch.stack(p.interactions(g, rows), dim=-1)
        image = torch.stack(p.interactions(g, rows, image=True), dim=-1)
        expected = p.alg.arr(
            [
                [
                    3.218236372099 + 5.997427990141j,
                    0.001065340907 + 0.027515497887j,
                    3.207814778313 + 5.977984340935j,
                ],
                [
                    4.084723939196 - 0.292780094433j,
                    0.008658675770 + 0.009462457602j,
                    4.071490945899 - 0.291839255607j,
                ],
            ],
            "complex128",
        )
        self.assertEqual(image[1, 1, 1], 0j)
        self.assertGreater(abs(image[0, 0, 1]), 1e-6)
        torch.testing.assert_close((direct + image)[[0, 1], cols], expected, atol=1e-9, rtol=1e-9)
        abc = p.solve(g, tile=6)[-1]
        z = impedance(p, abc).item()
        self.assertLess(abs(z - (90.581721525640 + 43.600430958722j)), 1e-6)
        # Unit 97 at theta=33, phi=42 and theta=75, phi=204 degrees.
        angles = p.alg.arr([[33, 42], [75, 204]]) * p.profile.radians_per_degree
        actual = torch.stack(p.field(g, abc, *angles.T), dim=-1)
        expected = p.alg.arr(
            [
                [0.449403687112 - 0.393581348408j, 0.001654057050 + 0.097989356802j],
                [-0.023600279540 + 0.442005081395j, -0.023394407052 + 0.019291944423j],
            ],
            "complex128",
        )
        torch.testing.assert_close(actual, expected, atol=1e-9, rtol=1e-9)

    def test_table_identity_and_fixed_frequency(self):
        m = oblique()
        table = generate(*m.soil, m.f)
        p = Plan(m, ground_table=table)
        g = p.geometry(frequency=m.f * 1e6)
        other = Plan(replace(m, soil=(m.soil[0], table.epsc.imag)))
        torch.testing.assert_close(p.solve(g)[0], other.solve()[0], rtol=1e-12, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "soil and frequency"):
            Plan(replace(m, f=m.f / 2), ground_table=table)
        with self.assertRaisesRegex(ValueError, "soil and frequency"):
            Plan(replace(m, soil=(20, 0.005)), ground_table=table)
        with self.assertRaisesRegex(ValueError, "requires GN 2"):
            Plan(replace(m, ground=0), ground_table=table)
        for freq in (m.f * 2e6, [m.f * 1e6], p.alg.arr(m.f * 1e6).requires_grad_()):
            with self.assertRaisesRegex(ValueError, "fixed frequency"):
                p.geometry(frequency=freq)
        with self.assertRaisesRegex(ValueError, "fixed frequency"):
            p.solve(replace(g, wavelength=2 * g.wavelength))
        with self.assertRaisesRegex(ValueError, "ground"):
            p.geometry(starts=p.starts - p.alg.arr([0, 0, 1]))
        with self.assertRaisesRegex(ValueError, "patches"):
            Plan(SimpleNamespace(patches=(object(),)))

    def test_shape_gradients_and_batches(self):
        p = Plan(oblique())

        def raise_pair(h):
            shift = p.alg.arr([0, 0, 1]) * h[..., None, None]
            g = p.geometry(starts=p.starts + shift, ends=p.ends + shift)
            return impedance(p, p.solve(g)[-1]).real

        def scale_radii(scale):
            g = p.geometry(radii=p.radius * scale[..., None])
            return impedance(p, p.solve(g)[-1]).real

        # Stay within the same quadrature, image and interpolation choices.
        for resistance, center, step in ((raise_pair, 0, 1e-6), (scale_radii, 1, 1e-4)):
            with self.subTest(geometry=resistance.__name__):
                x = p.alg.arr(center).requires_grad_()
                (gradient,) = torch.autograd.grad(resistance(x), x)
                minus, plus = resistance(p.alg.arr([center - step, center + step]))
                self.assertGreater(abs(gradient), 1)
                estimate = (plus - minus) / (2 * step)
                torch.testing.assert_close(gradient, estimate, rtol=2e-4, atol=2e-4)


class NearFieldTests(unittest.TestCase):
    def assertPrinted(self, value, row):
        # Relative precision of E11.4 and half a printed centidegree.
        np.testing.assert_allclose(abs(value), row[::2], atol=0, rtol=5e-5)
        np.testing.assert_allclose(np.angle(value, deg=True), row[1::2], atol=0.005, rtol=0)

    def test_nefld_nhfld_with_ek(self):
        # First point on the native 2 x 2 x 2 grids, all Cartesian components.
        for ground, e, h in [
            (
                -1,
                (1.3493, 109.01, 1.1059, 113.46, 0.73837, 108.75),
                (0.0014805, -71.70, 0.0022049, -73.21, 0.0062471, 110.83),
            ),
            (
                0,
                (1.0951, 126.45, 0.87517, 127.11, 0.78276, 98.04),
                (0.0011247, -44.42, 0.0028573, -105.76, 0.0051825, 113.48),
            ),
            (
                1,
                (1.041, 138.89, 0.78232, 135.01, 0.83193, 90.58),
                (0.0011014, -31.48, 0.0033796, -119.28, 0.0045884, 114.87),
            ),
            (
                2,
                (1.123, 125.26, 0.84174, 127.25, 0.79248, 93.73),
                (0.0011382, -43.11, 0.0028862, -104.48, 0.0052378, 114.72),
            ),
        ]:
            with self.subTest(ground=ground):
                plan = Plan(replace(oblique(), ground=ground))
                g = plan.geometry()
                abc = plan.solve(g)[-1]
                points = [[0.16, -0.21, 0.19], [1.16, -0.06, 0.79]]
                electric, magnetic = fields(g, abc, points, plan=plan)
                self.assertPrinted(electric[0], e)
                self.assertPrinted(magnetic[0], h)
                if ground == 2:
                    self.assertPrinted(
                        electric[1], (0.17902, -146.70, 0.35030, 159.33, 0.034792, -138.53)
                    )
                    # The later NEC2DX NHFLD computes a curl of six samples.
                    e_dx, h_dx = fields(g, abc, points, plan=plan, dx_ground_h=True)
                    np.testing.assert_array_equal(e_dx, electric)
                    self.assertPrinted(
                        h_dx[0], (0.0011425, -42.42, 0.0029089, -108.39, 0.0049078, 113.00)
                    )
                    self.assertPrinted(
                        h_dx[1], (0.0004992, -11.13, 0.00010772, -158.70, 0.00080692, 159.27)
                    )

    def test_ek_beyond_end_and_invalid_samples(self):
        wire = Wire(1, 11, (0, 0, 0.21), (0, 0, 0.71), 0.009)
        p = Plan(Model((wire,), ((1, 6, 1.0),), 299.8, 2, ek=True))
        g = p.geometry()
        abc = p.solve(g)[-1]
        # GXX interchanges the two radii beyond this wire end.
        points = [[0.003, 0.001, 0.73], [0, 0, 0.73], [0.003, 0.001, 0.65]]
        electric, magnetic = fields(g, abc, points, plan=p)
        self.assertPrinted(electric[0], (1.7501, -131.27, 0.58336, -131.27, 21.883, -135.08))
        self.assertPrinted(electric[1], (2.6529e-11, -43.84, 0, 0, 22.127, -135.04))
        self.assertPrinted(electric[2], (17.382, -126.36, 5.7932, -126.36, 0.16713, 60.21))
        self.assertPrinted(magnetic[2], (0.0089663, 139.93, 0.026899, -40.07, 0, 0))
        _, h_dx = fields(g, abc, points, plan=p, dx_ground_h=True)
        self.assertPrinted(h_dx[2], (0.0090088, 139.66, 0.027, -40.32, 0.00071750, 137.12))
        with self.assertRaisesRegex(ValueError, "below ground"):
            fields(g, abc, [[0.2, 0, -0.01]], plan=p)
        with self.assertRaisesRegex(ValueError, "stencil"):
            fields(g, abc, [[0.2, 0, 0.0005]], plan=p, dx_ground_h=True)
