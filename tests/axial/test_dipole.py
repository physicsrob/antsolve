"""Public dipole geometry, drive and material semantics."""

import unittest

import torch

from antsolve import DefaultSolver, NEC2
from antsolve.solvers.axial import AirGap, Jacket, VoltageSpan
from antsolve.solvers.axial._solve import _section


GAP = AirGap(0.002, 0.0005)
BASE = dict(length=0.5, radius=0.001, frequency_hz=285e6, feed=GAP)


class Geometry(unittest.TestCase):
    def test_coverage(self):
        both = Jacket(0.0015, 2.3)
        section, _ = _section(0.5, 0.001, GAP, both)
        self.assertEqual(
            (section.inner, section.outer, section.start, section.end), (0.001, 0.0015, 0.001, 0.25)
        )
        section, _ = _section(0.5, 0.001, VoltageSpan(0.002), both)
        self.assertIsNone(section.source_radius)
        self.assertEqual(section.start, 0)
        collar = Jacket(0.0015, 2 - 0.1j, start=0, end=0.002, inner_radius=0.00105)
        section, eps = _section(0.5, 0.001, GAP, collar)
        self.assertEqual(
            (section.inner, section.outer, section.start, section.end),
            (0.00105, 0.0015, 0.0, 0.002),
        )
        self.assertEqual(eps.item(), 2 - 0.1j)

    def test_input_checks(self):
        self.assertFalse(hasattr(NEC2(), "solve_dipole"))
        solver = DefaultSolver()
        live = torch.tensor(0.1, requires_grad=True)
        for key, values in {
            "feed": (
                None,
                0.002,
                VoltageSpan(0),
                VoltageSpan(0.5),
                AirGap(-1, 0),
                AirGap(0.002, 0.01),
            ),
            "length": (-1, True, [1], float("nan"), float("inf"), 1j, live),
            "radius": (-1, 0, live),
            "jacket": (
                2,
                Jacket(0.001, 2),
                Jacket(0.002, 2, inner_radius=0.0009),
                Jacket(0.002, 2, start=-0.1),
                Jacket(0.002, 2, end=0.5),
                Jacket(0.002, 2, start=0.02, end=0.01),
                Jacket(live, 2),
                *(Jacket(0.0015, eps) for eps in (-1, 1 + 1j, True, None, [1], float("nan"))),
            ),
            "frequency_hz": (0.0, float("inf"), live),
            "level": (False, 0, 4, 2.5),
            "voltage": (True, 0, [1, 2], float("nan")),
            "limit_bytes": (0, None, 5, True),
        }.items():
            for value in values:
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    solver.solve_dipole(**{**BASE, key: value})
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            DefaultSolver(max_matrix_bytes=100).solve_dipole(**BASE)

    def test_no_detached_geometry(self):
        with torch.autograd.forward_ad.dual_level():
            radius = torch.tensor(0.001, dtype=torch.float64)
            moving = torch.autograd.forward_ad.make_dual(radius, torch.ones_like(radius))
            with self.assertRaisesRegex(ValueError, "fixed"):
                DefaultSolver().solve_dipole(**{**BASE, "radius": moving})


class Results(unittest.TestCase):
    def test_phasor_power_and_material_loss(self):
        voltage = torch.tensor(0.5 - 0.25j, dtype=torch.complex128, requires_grad=True)
        er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
        with torch.device("meta"):
            state = DefaultSolver().solve_dipole(
                **BASE, voltage=voltage, jacket=Jacket(0.0015, er - 0.05j, start=0.003, end=0.245)
            )
        self.assertEqual(state.current.dtype, torch.complex128)
        self.assertEqual(state.current.device.type, "cpu")
        torch.testing.assert_close(state.impedance * state.current, voltage)
        losses = state.absorbed_power()
        radiation = state.radiated_power()
        self.assertGreater(losses, 0)
        self.assertGreater(radiation, 0)
        self.assertLess(abs((radiation + losses) / state.accepted_power - 1), 1e-3)
        field = state.far_field([(1, 0, 0), (0, 0, 1)])
        torch.testing.assert_close(field[1], torch.zeros_like(field[1]))
        self.assertGreater(abs(field[0, 2]), 0)
        cost = losses + radiation + field.abs().square().sum()
        dv, de = torch.autograd.grad(cost, (voltage, er))
        torch.testing.assert_close(dv, 2 * cost / voltage.conj(), rtol=1e-9, atol=1e-12)
        self.assertTrue(torch.isfinite(de) and de != 0)
        self.assertLess(state.relative_residual, 1e-5)

    def test_bare_open_span(self):
        tx = DefaultSolver().solve_dipole(**{**BASE, "feed": VoltageSpan(0.002)})
        self.assertEqual(tx.absorbed_power(), 0)
        # The archival "span" fixture has metal disks closing both tips.
        # Use the 1024-mode open tube with this 2 mm span from
        # experiments/field/insulated/span.csv. The 512-to-1024 shift
        # was 4.9 mΩ. Closing the tips moves the result by 0.36 Ω.
        self.assertLess(abs(tx.impedance.item() - (72.37128 + 1.16849j)), 0.025)
        self.assertLess(abs(tx.radiated_power() / tx.accepted_power - 1), 1e-3)
