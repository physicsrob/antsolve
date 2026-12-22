"""Differential electrostatics, power and sensitivities for insulated pairs."""

from math import acosh, log, sqrt, tau
import unittest
from unittest.mock import patch

import torch

from antsolve.solvers.coated._section import RoundConductor, solve
from antsolve.solvers.joint.types import ETA, K_PER_HZ

_C = tau / K_PER_HZ
_Q = tau / (ETA * _C)
_F = 1e7
_LEFT = RoundConductor(0.0005, 0.001, 2.3 - 0.04j)
_RIGHT = RoundConductor(0.0008, 0.0013, 4 - 0.16j)


def _line(first=_LEFT, second=_RIGHT, **options):
    return solve(first, second, **{"spacing": 0.0024, "frequency_hz": _F, **options})


def _objective(values):
    a, b, e, h, a2, b2, e2, h2, d, f = values.unbind()
    left = RoundConductor(a, b, e - 1j * h)
    right = RoundConductor(a2, b2, e2 - 1j * h2)
    line = _line(left, right, spacing=d, frequency_hz=f)
    return (
        line.characteristic_impedance.real
        + 3 * line.characteristic_impedance.imag
        + 700 * line.attenuation
        + 0.8e6 * line.jacket_heat(1.1j)[1]
        + 1e9 * line.inductance
        - 1e11 * line.capacitance.real
    )


class Section(unittest.TestCase):
    def test_bare_unequal_and_spacing_slope(self):
        # Two isolated cylinders in vacuum support the exact TEM mode.
        a, b, distance = 0.0006, 0.0008, 0.0021
        d = torch.tensor(distance, dtype=torch.float64, requires_grad=True)
        u = (distance**2 - a**2 - b**2) / (2 * a * b)
        norm = acosh(u)
        f = 20e9
        pair = _line(
            RoundConductor(a),
            RoundConductor(b),
            spacing=d,
            frequency_hz=f,
            max_matrix_bytes=1,
        )
        self.assertEqual((pair.order, pair.relative_residual, pair.relative_change), (0, 0, 0))
        self.assertEqual(pair.capacitance.dtype, torch.complex128)
        self.assertEqual(pair.inductance.dtype, torch.float64)
        self.assertAlmostEqual(pair.capacitance.item() / (_Q / norm), 1, places=13)
        self.assertAlmostEqual(pair.inductance.item() * _C**2 * (_Q / norm), 1, places=13)
        self.assertAlmostEqual(pair.phase_velocity.item() / _C, 1, places=13)
        self.assertAlmostEqual(pair.propagation_constant.item() / (1j * K_PER_HZ * f), 1)
        self.assertEqual(pair.attenuation.item(), 0)
        self.assertEqual(pair.conductance.item(), 0)
        (slope,) = torch.autograd.grad(pair.capacitance.real, d)
        exact = -_Q * distance / (a * b * sqrt(u * u - 1) * norm**2)
        self.assertAlmostEqual(slope.item() / exact, 1, places=13)

    def test_transparent_layer_has_exact_energy_at_air(self):
        # The squared vacuum image moments in an annulus form two
        # logarithmic series. This derivative remains nonzero even though
        # replacing the entire layer by air leaves the fields unchanged.
        a, b, d = 0.00055, 0.0011, 0.0026
        eps = torch.tensor(1 + 0j, dtype=torch.complex128, requires_grad=True)
        left = RoundConductor(a, b, eps)
        right = RoundConductor(a)
        line = _line(left, right, spacing=d)
        bare = _line(right, right, spacing=d)
        self.assertEqual(line.capacitance.item(), bare.capacitance.item())
        focus = (d - sqrt(d * d - 4 * a * a)) / 2
        rho = b / (d - focus)
        norm = 2 * acosh(d / (2 * a))
        energy = log(b / a) + 0.5 * log((1 - rho**2 * (a / b) ** 4) / (1 - rho**2))
        exact = _Q * energy / norm**2
        self.assertAlmostEqual(line.capacitance_sensitivity[0].item() / exact, 1, places=13)
        self.assertEqual(line.capacitance_sensitivity[1].item(), 0)
        (slope,) = torch.autograd.grad(line.capacitance.real, eps, retain_graph=True)
        self.assertAlmostEqual(slope.item() / exact, 1, places=13)
        (loss,) = torch.autograd.grad(line.conductance, eps)
        self.assertAlmostEqual(loss.item() / (-1j * tau * _F * exact), 1, places=13)
        near = _line(RoundConductor(a, b, 1 - 1e-16j), right, spacing=d)
        self.assertAlmostEqual(near.conductance.item() / (1e-16 * tau * _F * exact), 1, places=13)

    def test_unequal_against_bipolar_elements(self):
        # Conforming finite elements on the complete transverse plane,
        # experiments/lab/cross/results.csv, 'unequal'. The two voltages
        # there are +1 and -1 V peak, so the differential voltage is 2 V.
        d = torch.tensor(0.0024, dtype=torch.float64, requires_grad=True)
        line = _line(spacing=d)
        c = line.capacitance
        (re,) = torch.autograd.grad(c.real, d, retain_graph=True)
        (im,) = torch.autograd.grad(c.imag, d)
        for value, target in (
            (c.item(), 3.9071178066e-11 - 4.6328062131e-13j),
            (complex(re.item(), im.item()), -4.1143106266e-8 + 1.3741229351e-9j),
            (line.capacitance_sensitivity[0].item(), 5.3111240357e-12 + 2.6114088752e-14j),
            (line.characteristic_impedance.item(), 112.948849132 + 0.669613465j),
            (line.propagation_constant.item(), 0.001643959374 + 0.277299261336j),
            (line.jacket_heat(2)[0].item(), 2.6698183803e-5),
            (line.jacket_heat(2)[1].item(), 3.1519376055e-5),
        ):
            self.assertLess(abs(value / target - 1), 1e-7)

    def test_forward_wave_power_loss(self):
        line = _line()
        v = torch.tensor(1.25 - 0.7j, dtype=torch.complex128, requires_grad=True)
        power = 0.5 * v.abs().square() * line.characteristic_impedance.reciprocal().real
        losses = line.jacket_heat(v)
        self.assertTrue((losses > 0).all())
        torch.testing.assert_close(losses.sum(), 2 * line.attenuation * power, atol=0, rtol=1e-13)
        terminal = -tau * _F * line.capacitance.imag
        torch.testing.assert_close(line.conductance, terminal, atol=0, rtol=1e-13)
        (dv,) = torch.autograd.grad(losses.sum(), v)
        torch.testing.assert_close(dv, v * terminal, atol=0, rtol=1e-13)
        self.assertTrue((line.jacket_heat(0) == 0).all())

    def test_scale_and_swap(self):
        x, y = _LEFT, _RIGHT
        with torch.device("meta"):
            ref = _line()
            swap = _line(y, x)
            scale = _line(
                RoundConductor(0.5, 1, x.epsilon_r),
                RoundConductor(0.8, 1.3, y.epsilon_r),
                spacing=2.4,
                frequency_hz=_F / 1000,
            )
        for name in (
            "capacitance",
            "inductance",
            "characteristic_impedance",
            "phase_velocity",
            "effective_permittivity",
        ):
            for other in (swap, scale):
                torch.testing.assert_close(
                    getattr(ref, name), getattr(other, name), rtol=1e-13, atol=0
                )
        for name in ("jacket_conductance", "capacitance_sensitivity"):
            torch.testing.assert_close(
                getattr(ref, name), getattr(swap, name).flip(0), rtol=1e-13, atol=0
            )
        for name in ("propagation_constant", "jacket_conductance"):
            torch.testing.assert_close(
                getattr(ref, name), 1000 * getattr(scale, name), rtol=1e-13, atol=0
            )

    def test_live_geometry_material_and_frequency(self):
        x = torch.tensor(
            [0.0005, 0.001, 2.3, 0.04, 0.0008, 0.0013, 4, 0.16, 0.0024, _F],
            dtype=torch.float64,
            requires_grad=True,
        )
        v = x.detach() * torch.linspace(-0.2, 0.7, 10, dtype=x.dtype)
        (gradient,) = torch.autograd.grad(_objective(x), x)
        _, forward = torch.func.jvp(_objective, (x.detach(),), (v,))
        torch.testing.assert_close(gradient @ v, forward, atol=1e-11, rtol=1e-11)
        for i, change in enumerate(torch.diag(x.detach() * 5e-6)):
            with self.subTest(parameter=i), torch.no_grad():
                diff = (_objective(x + change) - _objective(x - change)) / 2
                torch.testing.assert_close(gradient @ change, diff, atol=2e-11, rtol=1e-6)

    def test_refinement_for_close_conductors(self):
        wire = RoundConductor(0.001, 0.002, 6.5 - 0.03j)
        with self.assertRaisesRegex(ArithmeticError, "harmonics"):
            _line(wire, wire, spacing=0.00404, order=64)
        pair = _line(wire, wire, spacing=0.00404, order=128)
        refined = _line(wire, wire, spacing=0.00404, order=256)
        self.assertLess(pair.relative_residual, 1e-12)
        self.assertLess(pair.relative_change, 1e-7)
        torch.testing.assert_close(pair.capacitance, refined.capacitance, rtol=1e-10, atol=0)
        torch.testing.assert_close(
            pair.jacket_conductance, refined.jacket_conductance, rtol=1e-10, atol=0
        )

    def test_physical_and_workload_limits(self):
        for invalid in (
            RoundConductor(0),
            RoundConductor(False),
            RoundConductor(1e-4 + 0j),
            RoundConductor(0.001, 0.001),
            RoundConductor(0.001, 0.0009),
            RoundConductor(0.001, epsilon_r=2),
            *(RoundConductor(1e-4, 5e-4, e) for e in (0, -1, 1 + 1j, float("inf"), [1])),
        ):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                _line(invalid)
        with self.assertRaises(TypeError):
            _line(0.001)
        with patch.object(torch.linalg, "solve", side_effect=AssertionError):
            for key, values in {
                "spacing": (0.001, 0.0023, float("nan"), torch.ones(1).expand(10**8)),
                "frequency_hz": (-1, 0, 8e9),
                "order": (0, 7, 513, 8.5, True),
                "max_matrix_bytes": (True, 0, 16 * 128**2 - 1),
            }.items():
                for x in values:
                    with self.subTest(key=key), self.assertRaises(ValueError):
                        _line(**{key: x})
        line = _line()
        with self.assertRaises(ValueError):
            line.jacket_heat([1, -1])
