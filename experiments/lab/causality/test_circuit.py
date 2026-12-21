"""Independent local checks of the passive circuit and finite-band identities."""

from unittest import TestCase

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator

from .circuit import K, MODELS, bounds, fit, markers, residuals, response
from .dispersion import cauchy


class CircuitTests(TestCase):
    def test_external_and_internal_capacitors_are_indistinguishable(self):
        # Normalize frequency by the pole and admittance in mS.
        p, g, q, c = 0.43, 16, 7, 0.29
        x = np.geomspace(0.002, 50, 250)
        u = 1j * x / p
        a = g / q
        h = K * p * c
        a1 = a + h
        a2 = a1 * h / a
        ell = a / a1**2
        r = q * ell
        # Series capacitor followed by parallel R, L and C.
        y = 1 / (1 / (u * a1) + 1 / (1 / r + 1 / (u * ell) + u * a2))
        np.testing.assert_allclose(y, response("Chu+C", x, (p, g, q, c)), rtol=5e-13)

    def test_boxes_and_jacobian(self):
        data = markers("jiao")
        for model in MODELS:
            n = 4 if model.endswith("+C") else 3
            par = [0.43, 16, 7, 0.31][:n]
            vector = np.r_[par, np.linspace(-0.9, 0.9, len(data.x))]
            jac = residuals(model, data, vector, True)
            for j in range(len(vector)):
                step = np.zeros_like(vector)
                step[j] = 1e-6
                estimate = (
                    residuals(model, data, vector + step) - residuals(model, data, vector - step)
                ) / 2e-6
                np.testing.assert_allclose(estimate, jac[:, j], rtol=1e-5, atol=1e-6)
            lo, hi = bounds(model, par, data)
            x = data.x + data.dx * np.linspace(-1, 1, 2049)[:, None]
            z = data.pick(response(model, x, par))
            self.assertTrue(np.all((z >= lo - 1e-12) & (z <= hi + 1e-12)))
            np.testing.assert_allclose(z.min(axis=0), lo, atol=1e-6)
            np.testing.assert_allclose(z.max(axis=0), hi, atol=1e-6)

    def test_recover_known_circuit_on_separate_abscissas(self):
        data = markers("burke")
        nominal = (0.43, 15, 7, 0.32)
        samples = data.with_values(response("Chu+C", data.x, nominal))
        params, error = fit("Chu+C", samples)
        np.testing.assert_allclose(params, nominal, rtol=1e-8)
        self.assertLess(error, 1e-7)

    def test_cauchy_integrals_at_and_between_knots(self):
        knots = np.array([0.2, 0.235, 0.4, 0.43, 0.45, 0.59])
        y = np.array([0.5, 0.7, 10, 15, 13, 2])
        for method in ("linear", "pchip"):
            pchip = PchipInterpolator(knots, y)

            def f(x):
                return np.interp(x, knots, y) if method == "linear" else pchip(x)

            for z in (0.427, 0.43, -0.43):

                def integrand(t):
                    if z < 0:
                        return f(t) / (t - z)
                    return (f(t) - f(z)) / (t - z) if t != z else pchip.derivative()(z)

                value = quad(
                    integrand, knots[0], knots[-1], points=knots, epsabs=1e-10, epsrel=1e-11
                )[0]
                if z > 0:
                    value += f(z) * np.log((knots[-1] - z) / (z - knots[0]))
                self.assertAlmostEqual(value, cauchy(knots, y, z, method)[0], delta=1e-8)
