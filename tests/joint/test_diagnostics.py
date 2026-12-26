"""Transfer, dielectric, conductor, jacket and half-space checks on driven surfaces."""

from math import pi
import unittest
from unittest.mock import call, patch

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers import diagnostics as checks
from antsolve.solvers.joint import Jacket, box, cube, round_dipole
from antsolve.solvers.joint._earth import Earth
from antsolve.solvers.joint.solve import PowerSplit, SurfaceSolution
from antsolve.solvers.joint.types import ETA, K_PER_HZ, Currents


def port(y=0.0):
    return round_dipole((-0.15, y, 0.24), (0.15, y, 0.24), 0.002, 0.012, m=0, arm=4, parts=2)


class SurfaceDiagnostics(unittest.TestCase):
    def test_all_heat_and_both_ground_paths(self):
        voltage = torch.tensor(1.5, dtype=torch.float64, requires_grad=True)
        state = DefaultSolver().solve_surfaces(
            port(),
            frequency_hz=380e6,
            conductivity=58e6,
            solid=cube((0, 0.07, 0.24), 0.06, 1),
            epsilon_r=4 - 0.2j,
            ground=Soil(13, 0.005),
            order=8,
            ground_order=8,
            jacket=Jacket(0.0025, 2.1 - 0.1j),
            voltage=voltage,
        )
        p = checks.power_balance(state, orders=(6, 10))
        self.assertIsInstance(p, checks.PowerBalance)
        with torch.no_grad():
            split = state.power_split(order=10)
            solid = state.absorbed_power(order=10)
            metal, jacket = state.conductor_losses.sum(), state.jacket_losses.sum()
            for term in (metal, jacket, solid, split.ground_propagating, split.ground_evanescent):
                self.assertGreater(term, 0)
            torch.testing.assert_close(p.ground_w, split.ground, rtol=1e-12, atol=0)
            torch.testing.assert_close(p.dissipated_w, metal + jacket + solid, rtol=1e-12, atol=0)
            self.assertLess(p.residual_w.abs(), 1e-4 * p.accepted_w)
        total = p.radiated_w + p.ground_w + p.dissipated_w
        (slope,) = torch.autograd.grad(total, voltage)
        torch.testing.assert_close(slope, 2 * total / voltage, rtol=1e-10, atol=0)

    def test_reciprocal_pair_and_external_illumination(self):
        system = DefaultSolver().prepare_surfaces((port(), port(0.1)), frequency_hz=380e6, order=8)
        a, b = system.solve_drives(((1, 0), (0, 1)))
        matrix = torch.stack((a.current, b.current), dim=1)
        direction = (0, 0.6, 0.8)
        rx = system.solve(voltage=0, incident=(direction, (1, 0, 0)))
        with patch.object(type(system), "_solve", side_effect=AssertionError("new solve")):
            self.assertGreater(matrix[1, 0].imag.abs(), 1e-7)
            self.assertLess(checks.reciprocity(matrix).max_abs, 1e-12)
            self.assertGreater(checks.minimum_conductance_s(matrix), 0)
            # Check a different path through the solver. For a plane wave
            # of 1 V/m, both short-circuit currents predict the x component
            # of rE under the corresponding 1 V transmitting drives.
            observed = torch.stack([s.far_field([direction])[0, 0] for s in (a, b)])
            predicted = -1j * a.k * ETA / (4 * pi) * rx.current
            self.assertLess(checks.change(predicted, observed).max_abs, 1e-8)
            power = checks.power_balance(a, orders=(4, 8))
            self.assertLess(power.residual_w.abs(), power.accepted_w * 1e-5)
            self.assertEqual(power.ground_w, 0)
            self.assertEqual(power.dissipated_w, 0)
            with self.assertRaisesRegex(ValueError, "plane wave"):
                checks.power_balance(rx)

        # Opposing quadrature changes can vanish from the sum.
        def split(*values):
            return PowerSplit(*torch.tensor(values, dtype=torch.float64))

        with (
            patch.object(type(a), "power_split", side_effect=(split(4, 2, 1), split(3, 4, 0))),
            patch.object(
                type(a),
                "absorbed_powers",
                side_effect=(torch.tensor([2.0, 1.0]), torch.tensor([1.0, 2.0])),
            ),
        ):
            p = checks.power_balance(a)
            self.assertEqual(p.quadrature_change_w, 0)
            self.assertEqual(p.component_change_w, 6)

    def test_distant_in_phase_dipoles(self):
        frequency = 380e6
        separation = 5.25 * 2 * pi / (K_PER_HZ * frequency)
        system = DefaultSolver().prepare_surfaces(
            (port(), port(separation)), frequency_hz=frequency, order=8
        )
        (pair,) = system.solve_drives(((1, 1),))
        sized = checks.power_balance(pair)
        fixed = checks.power_balance(pair, orders=(8, 16))

        reference = pair.power_split(order=48).radiated
        torch.testing.assert_close(sized.radiated_w, reference, rtol=1e-8, atol=0)
        self.assertLess(sized.residual_w.abs(), 1e-4 * sized.accepted_w)
        self.assertEqual(fixed.orders, (8, 16))
        self.assertGreater(fixed.residual_w.abs(), 1e-2 * fixed.accepted_w)

    def test_long_solid_heat_above_pec(self):
        solid = box((0, 0, 3), (0.1, 0.1, 5.25), (1, 1, 3))
        # Drive each cap diagonal from the same corner, accounting for RWG orientation.
        x, y, z = solid.xyz.transpose(2, 0, 1)
        caps = np.ptp(z, axis=1) == 0
        labels = solid.mapping[caps[:, None] & (x < 0) & (y > 0)]
        self.assertEqual(len(labels), 2)
        j = torch.zeros(solid.n, dtype=torch.complex128)
        for label in labels:
            j[abs(label) - 1] = int(np.sign(label))
        body = Currents(solid, j.real.new_zeros(3), j, torch.zeros_like(j))
        # Zero incident field leaves just negative scattered power in the heat integral.
        state = SurfaceSolution(
            2 * pi, (body,), j.new_ones(()), j.new_ones(()), 0, j.real[:0], j.real[:0],
            _incident=(j.new_zeros(2 * solid.n),), _plane_wave=None, _earth=Earth(None, 8),
        )
        reference = state.absorbed_power(order=40)
        torch.testing.assert_close(state.absorbed_power(order=36), reference)
        torch.testing.assert_close(state.absorbed_power(), reference)
        sky = PowerSplit(*j.real.new_zeros(3))
        with patch.object(SurfaceSolution, "power_split", return_value=sky) as split:
            sized = checks.power_balance(state)
            self.assertCountEqual(split.call_args_list, [call(order=12), call(order=24)])
            fixed = checks.power_balance(state, orders=(12, 24))
        self.assertEqual(sized.orders, (12, 24))
        self.assertGreater(sized.heat_orders[1], 24)
        torch.testing.assert_close(sized.dissipated_w, reference)
        coarse = state.absorbed_power(order=sized.heat_orders[0])
        torch.testing.assert_close(sized.quadrature_change_w, sized.dissipated_w - coarse)
        self.assertIsNone(fixed.heat_orders)
        torch.testing.assert_close(fixed.dissipated_w, state.absorbed_power(order=24))
        self.assertGreater((fixed.dissipated_w - reference).abs(), 1e-6)
