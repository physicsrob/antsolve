"""End-to-end circular conductor excitation, work and sensitivity checks."""

from unittest import TestCase

import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import round_dipole

F = 1.8e9
CU = 58e6


def pair(x=0.003):
    return tuple(
        round_dipole((d, 0, -0.02), (d, 0, 0.02), 0.001, 0.004, arm=3, parts=2, m=2) for d in (0, x)
    )


def shifts(x):
    return ((0, 0, 0), (x, 0, 0))


class RoundSolve(TestCase):
    def test_matrix_currents_and_loss(self):
        s = DefaultSolver().prepare_surfaces(pair(), frequency_hz=F, order=8, conductivity=(CU, CU))
        y = s.admittance_matrix()
        torch.testing.assert_close(y.T, y)
        self.assertGreater(torch.linalg.eigvalsh(y.real).min(), 0)
        voltage = torch.tensor([1.0, -0.35 + 0.6j], dtype=torch.complex128)
        solution = s.solve(voltage=voltage)
        torch.testing.assert_close(solution.current, y @ voltage)
        with self.assertRaisesRegex(ValueError, "admittance_matrix"):
            _ = solution.impedance
        losses = solution.conductor_losses
        self.assertEqual(len(losses), 2)
        self.assertTrue((losses > 0).all())
        torch.testing.assert_close(
            solution.accepted_power,
            solution.radiated_power(order=8) + losses.sum(),
            atol=1e-13,
            rtol=5e-6,
        )
        self.assertEqual(solution.absorbed_power(), 0)
        self.assertEqual(len(solution.absorbed_powers()), 0)
        with self.assertRaisesRegex(ValueError, "touch|contact|intersect|clearance"):
            s.solve(voltage=voltage, shifts=shifts(-0.0012))

    def test_live_spacing(self):
        s = DefaultSolver().prepare_surfaces(pair(), frequency_hz=F, order=8, conductivity=(CU, None))

        def measure(x):
            state = s.solve(voltage=(1, -1), shifts=shifts(x))
            return torch.stack((state.current[0].imag, state.conductor_losses[0]))

        x = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
        reverse = torch.func.jacrev(measure)(x)
        h = 1.0e-7
        difference = (measure(h) - measure(-h)) / (2 * h)
        self.assertTrue((reverse.abs() > 1e-6).all())
        torch.testing.assert_close(reverse, difference, rtol=1e-5, atol=1e-9)

    def test_preflight(self):
        a, b = pair()
        for options in (
            dict(modes=(8, 1)),
            dict(order=30),
            dict(conductivity=CU),
            dict(conductivity=(0, None)),
        ):
            with self.assertRaises(ValueError):
                DefaultSolver().prepare_surfaces((a, b), frequency_hz=F, **options)
