"""Small-argument radiation survives cancellation, even for a closed polygon."""

from math import cos, pi, sin, tan
from decimal import Decimal
import unittest

import torch

import antsolve
from antsolve.solvers.integrals.pairs import _radiation, direct


def loop(n, size, offset):
    """Regular polygon of perimeter 1 m, translated before parsing the coordinates."""
    radius = 0.5 / (n * sin(pi / n))

    def point(i):
        angle = 2 * pi * i / n
        x = round(radius * cos(angle), 10)
        y = round(radius * sin(angle), 10)
        return f"{Decimal(str(x)) + offset} {y} 0"

    points = [point(i) for i in range(n)]
    wires = [
        f"GW {i + 1} 1 {a} {b} .000159"
        for i, (a, b) in enumerate(zip(points, points[1:] + points[:1], strict=True))
    ]
    return "\n".join(
        ["CE", *wires, "GE", f"FR 0 1 0 0 {299.8 * size}", "EX 0 1 1 0 1", "XQ", "EN", ""]
    )


class SmallStructures(unittest.TestCase):
    def test_projected_sinc_series_matches_the_dyadic(self):
        # A skew pair just inside the small-argument interval. The
        # independent complex exponential remains well resolved here.
        v = torch.tensor
        d = torch.float64
        delta = v([[0.03, -0.016, 0.04]], dtype=d, requires_grad=True)
        u = v([[0.6, 0, 0.8]], dtype=d)
        w = v([[0, -0.8, 0.6]], dtype=d)
        args = delta, u, w, v([0.017], dtype=d), v([0.025], dtype=d), v([0.002], dtype=d)
        found = _radiation(*args)
        expected = -direct(*args, order=12).imag
        torch.testing.assert_close(found, expected, rtol=1e-9, atol=1e-15)
        (slope,) = torch.autograd.grad(found.sum(), delta)
        (reference,) = torch.autograd.grad(expected.sum(), delta)
        torch.testing.assert_close(slope, reference, rtol=1e-7, atol=1e-12)

    def test_tiny_loop_radiation_resistance_and_translation(self):
        for n in (22, 88):
            for size in (1e-4, 1e-5):
                # Leading magnetic-dipole resistance for a polygon, area in wavelengths².
                area = size**2 / (4 * n * tan(pi / n))
                analytic = 320 * pi**4 * area**2
                results = []
                for offset in (0, 1):
                    (result,) = antsolve.simulate(loop(n, size, offset)).results
                    (z,) = result.impedances
                    results.append(z)
                    self.assertGreater(z.imag, 0)
                    self.assertAlmostEqual(z.real / analytic, 1, delta=1e-3)
                self.assertAlmostEqual(results[1].imag / results[0].imag, 1, delta=0.003)
