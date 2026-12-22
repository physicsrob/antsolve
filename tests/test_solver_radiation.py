"""Small-argument radiation survives cancellation, even for a closed polygon."""

import unittest

import torch

import antsolve
from compatibility.validation import native, protocol
from antsolve.solvers.integrals.pairs import _radiation, direct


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
                t = protocol.Trial("loop", n, size, "pec")
                deck = native.deck(t)
                results = []
                for source in (deck, native.translated_loop(deck)):
                    (result,) = antsolve.simulate(source).results
                    (z,) = result.impedances
                    results.append(z)
                    self.assertGreater(z.imag, 0)
                    self.assertAlmostEqual(z.real / protocol.small_loop_ohm(n, size), 1, delta=1e-3)
                self.assertAlmostEqual(results[1].imag / results[0].imag, 1, delta=0.003)
