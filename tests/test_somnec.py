"""SOMNEC generation, GNU record layout, and historical INTRP controls."""

import math
import struct
import unittest

import torch

from antsolve.kernels.somnec import generate, interpolate, read_grid
from tests.fixtures import FIXTURES


class GridTests(unittest.TestCase):
    def test_regions_and_unrounded_1981_samples(self):
        grid = generate(13, 0.005, 7.15)
        self.assertEqual(grid.epsc, 13 - 12.570634965034966j)
        self.assertEqual([a.shape for a in grid.regions], [(11, 10, 4), (17, 5, 4), (9, 8, 4)])
        self.assertTrue(all(a.dtype == torch.complex128 for a in grid.regions))
        # Native fort.21, including the analytic row, a near-axis Bessel
        # sample and a low-angle Hankel path between the branch cuts.
        pins = (
            (0, 0, 0, 0, -19.00799195411855 - 166.1364980178126j),
            (0, 1, 9, 0, -3.62954379992033e-6 - 4.26290243102882e-5j),
            (0, 4, 5, 3, 45.27166491159984 + 90.67773393881569j),
            (1, 14, 1, 1, -116.932827587084 + 124.070422237206j),
            (2, 8, 7, 2, 0.6652552153873 - 56.1002996590579j),
        )
        for region, i, j, k, expected in pins:
            value = grid.regions[region][i, j, k].item()
            self.assertAlmostEqual(value, expected, delta=1e-10 + 1e-10 * abs(expected))

    def test_no_contrast_and_lossless_dielectric(self):
        air = generate(1, 0, 100)
        self.assertTrue(all(not torch.count_nonzero(a) for a in air.regions))
        dielectric = generate(5, 0, 300)
        self.assertEqual(dielectric.epsc, 5 + 0j)
        self.assertAlmostEqual(
            dielectric.regions[1][14, 1, 1].item(), -77.761406358218 + 167.021552533182j, delta=1e-8
        )

    def test_explicit_imaginary_part_and_caller_ownership(self):
        first = generate(7, -3, 0)
        self.assertEqual(first.epsc, 7 - 3j)
        original = [a.clone() for a in first.regions]
        for a in first.regions:
            a.fill_(complex("nan"))
        for mhz in (0, 42):
            again = generate(7, -3, mhz)
            for a, b in zip(again.regions, original):
                torch.testing.assert_close(a, b, rtol=0, atol=0)
        self.assertAlmostEqual(
            original[2][8, 7, 2].item(), -9.46899236628843 - 59.2009630731301j, delta=1e-8
        )

    def test_invalid_parameters(self):
        for args in ((0, 0.005, 7), (1, 0, 0), (13, math.nan, 7), (4, 1e-3, math.inf)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                generate(*args)

    def test_native_interpolant_and_shifted_end_stencils(self):
        # 1981 INTRP called with the original fort.21. See test_somnec_reference.
        grid = generate(13, 0.005, 7.15)
        r = [0.052, 0.93, 0.984]
        theta = [0.43, 0.314, 0.9]
        expected = torch.tensor(
            [
                [
                    -14.8262332316814 - 110.05692161936j,
                    -82.2624856211322 - 92.0109172827994j,
                    -56.1462147929805 - 104.579150882875j,
                    59.2216070949175 + 101.773038203172j,
                ],
                [
                    -8.883175686593 - 57.0896485074791j,
                    -69.7237348979125 + 85.315983275821j,
                    -4.34385605364571 - 14.427509380128j,
                    9.79382868765421 + 11.5315573349718j,
                ],
                [
                    0.168174179724302 - 35.6890960565898j,
                    -24.9950132303124 + 17.5057106363676j,
                    -0.810429742905397 - 44.6163021001596j,
                    1.98279096166526 + 43.8151994981843j,
                ],
            ],
            dtype=torch.complex128,
        )
        result = torch.stack(interpolate(grid, r, theta), dim=-1)
        torch.testing.assert_close(result, expected, atol=1e-9, rtol=1e-10)
        scalar = torch.stack(interpolate(grid, r[0], theta[0]))
        torch.testing.assert_close(scalar, result[0], atol=0, rtol=0)

    def test_broadcast_and_coordinate_gradients(self):
        grid = generate(13, 0.005, 7.15)
        r = torch.tensor([[0.052], [0.913]], dtype=torch.float64, requires_grad=True)
        theta = torch.tensor([0.123, 0.613], dtype=torch.float64, requires_grad=True)

        def fields(x, y):
            return torch.stack(interpolate(grid, x, y), dim=-1)

        self.assertEqual(fields(r, theta).shape, (2, 2, 4))
        self.assertTrue(torch.autograd.gradcheck(fields, (r, theta)))

    def test_forward_mode_through_active_regions_and_shifted_stencils(self):
        grid = generate(13, 0.005, 7.15)
        # Regions 0 and 2 only. The last two points use shifted end stencils,
        # along the radius and then along both axes.
        r = torch.tensor([0.052, 0.93, 0.984], dtype=torch.float64)
        theta = torch.tensor([0.43, 0.9, 1.5], dtype=torch.float64)

        def fields(x, y):
            return torch.stack(interpolate(grid, x, y), dim=-1)

        h = 1e-6
        for dr, dt in ((1.0, 0.0), (0.0, 1.0)):
            with self.subTest(dr=dr, dt=dt):
                tangents = (torch.full_like(r, dr), torch.full_like(theta, dt))
                value, slope = torch.func.jvp(fields, (r, theta), tangents)
                torch.testing.assert_close(value, fields(r, theta), rtol=0, atol=0)
                ahead = fields(r + h * dr, theta + h * dt)
                behind = fields(r - h * dr, theta - h * dt)
                torch.testing.assert_close(slope, (ahead - behind) / (2 * h), rtol=1e-6, atol=1e-5)

        # The interpolant is linear in the samples of the regions in use, and
        # must not touch the others.
        def sampled(*regions):
            return torch.stack(interpolate(type(grid)(grid.epsc, regions), r, theta), dim=-1)

        unused = torch.full_like(grid.regions[1], math.nan)
        motion = (grid.regions[0], unused, grid.regions[2])
        value, slope = torch.func.jvp(sampled, grid.regions, motion)
        torch.testing.assert_close(slope, value, rtol=1e-13, atol=1e-13)


def _record(integer):
    # Increasing real and imaginary parts make axis or component swaps visible.
    payload = struct.pack("<2136d", *range(2136))
    payload += struct.pack(
        "<14d",
        7,
        -3,
        0.02,
        0.05,
        0.1,
        0.1745329252,
        0.0872664626,
        0.1745329252,
        0,
        0.2,
        0.2,
        0,
        0,
        0.3490658504,
    )
    payload += struct.pack("<6" + integer, 11, 17, 9, 10, 5, 8)
    marker = struct.pack("<i", len(payload))
    return marker + payload + marker


class RecordTests(unittest.TestCase):
    def test_dimension_width_and_fortran_array_order(self):
        for integer in ("i", "q"):
            grid = read_grid(_record(integer))
            self.assertEqual(grid.epsc, 7 - 3j)
            a, b, c = grid.regions
            self.assertEqual(a[1, 0, 0].item(), 2 + 3j)
            self.assertEqual(a[0, 1, 0].item(), 22 + 23j)
            self.assertEqual(a[0, 0, 1].item(), 220 + 221j)
            self.assertEqual(b[0, 0, 0].item(), 880 + 881j)
            self.assertEqual(c[-1, -1, -1].item(), 2134 + 2135j)

    def test_region_boundaries(self):
        grid = read_grid(_record("q"))
        for k, a in enumerate(grid.regions):
            a.fill_(k)
        r = [0.2, 0.200001, 0.200001]
        theta = [1.0, 0.3490658504, 0.3490658505]
        fields = torch.stack(interpolate(grid, r, theta))
        expected = torch.tensor([0, 1, 2], dtype=torch.complex128).expand_as(fields)
        torch.testing.assert_close(fields, expected, rtol=0, atol=1e-8)

    def test_reject_bad_framing_metadata_precision_and_nonfinite_data(self):
        blob = _record("q")
        malformed = [
            blob[:-1],
            blob + b"x",
            blob[:-4] + bytes(4),
            bytes(4) + blob[4:],
            _record("h"),
            bytes(8632),  # unsupported dimension width and Sun-4 single size
            blob[:4] + _record("i")[4:-4] + bytes(24) + blob[-4:],  # padded int32 dimensions
            blob[:-12] + struct.pack("<q", 7) + blob[-4:],  # last angular count
            blob[:-60] + struct.pack("<d", 0.35) + blob[-52:],  # final angular origin
            blob[:4] + struct.pack("<d", math.inf) + blob[12:],
            blob[:17092] + struct.pack("<d", math.nan) + blob[17100:],  # permittivity
        ]
        for i, data in enumerate(malformed):
            with self.subTest(case=i), self.assertRaises(ValueError):
                read_grid(data)

    def test_fortran_grids(self):
        # The two readers write identical field samples, with different
        # integer widths in the table header. Exercise both real formats.
        for args, filename in (
            ((13, 0.005, 7.15), "horizontal-g2.21"),
            ((13, 0.005, 299.792458), "sloped-g2.som"),
            ((4, 0.001, 10), "guide10.som"),
        ):
            with self.subTest(grid=filename):
                expected = generate(*args)
                actual = read_grid(FIXTURES / "ground" / filename)
                self.assertEqual(actual.epsc, expected.epsc)
                for a, b in zip(actual.regions, expected.regions, strict=True):
                    torch.testing.assert_close(a, b, atol=1e-9, rtol=1e-10)
