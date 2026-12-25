"""Loaded ideal TEM circuit checks without an exterior field solve."""

import cmath
import math
import unittest

import torch

from antsolve.solvers.joint import coax


class CoaxCircuitTest(unittest.TestCase):
    def test_series_loads(self):
        zc, whip, case = 50, 72 + 19j, 28 - 12j
        vs, zs = 2 - 0.4j, 15 + 3j
        y = torch.diag(torch.tensor([1 / whip, 1 / case], dtype=torch.complex128))
        gamma = (whip - zc) / (whip + zc)
        for theta in (0, math.pi / 2, math.pi, 0.43):
            with self.subTest(theta=theta):
                result = coax.solve(y, zc=zc, theta=theta, vs=vs, zs=zs, bond_ohm=None)
                # Translate the reflected voltage wave to the source plane.
                reflected = gamma * cmath.exp(-2j * theta)
                line_z = zc * (1 + reflected) / (1 - reflected)
                current = vs / (zs + case + line_z)
                forward = zc * current / (1 - reflected)
                whip_v = forward * cmath.exp(-1j * theta) * (1 + gamma)
                case_v = -case * current

                self.assertAlmostEqual(result.voltage[0].item(), whip_v)
                self.assertAlmostEqual(result.voltage[1].item(), case_v)
                self.assertAlmostEqual(result.input_current.item(), current)
                self.assertAlmostEqual(result.input_impedance.item(), case + line_z)
                self.assertAlmostEqual(result.line_voltage.item(), line_z * current)
                accepted = (abs(whip_v)**2 / whip.conjugate()
                            + abs(case_v)**2 / case.conjugate()).real / 2
                series = zs.real * abs(current)**2 / 2
                self.assertAlmostEqual(result.accepted_power.item(), accepted)
                self.assertAlmostEqual(result.source_series_power.item(), series)
                self.assertAlmostEqual((vs * current.conjugate()).real / 2, accepted + series)

    def test_coupled_zero_length(self):
        y = torch.tensor([[2 + 1j, -0.5j], [-0.5j, 4]], dtype=torch.complex128) / 100
        drive = y.new_tensor([1, -1])
        # At zero length the two ports share a differential drive.
        expected_z = drive @ torch.linalg.solve(y, drive)
        result = coax.solve(y, zc=50, theta=0, vs=2, zs=10, bond_ohm=None)
        expected_i = 2 / (10 + expected_z)
        torch.testing.assert_close(result.input_impedance, expected_z)
        torch.testing.assert_close(result.current, drive * expected_i)
        torch.testing.assert_close(result.voltage, torch.linalg.solve(y, drive * expected_i))
        off = coax.solve(y, zc=50, theta=0, vs=0, zs=10, bond_ohm=None)
        torch.testing.assert_close(off.input_impedance, expected_z)
        self.assertEqual(off.input_current.item(), 0)

    def test_bonded_line_impedance(self):
        zc, whip = 50, 72 + 19j
        gamma = (whip - zc) / (whip + zc)
        mutual = 0.003 + 0.004j
        y = torch.tensor([[1 / whip, mutual], [mutual, 0.02]], dtype=torch.complex128)
        for theta in (0, math.pi / 2, 0.43):
            with self.subTest(theta=theta):
                reflected = gamma * cmath.exp(-2j * theta)
                expected = zc * (1 + reflected) / (1 - reflected)
                result = coax.solve(y, zc=zc, theta=theta, bond_ohm=0)
                self.assertAlmostEqual(result.input_impedance.item(), expected)
                self.assertEqual(result.voltage[1].item(), 0)
                self.assertEqual(result.bond_power.item(), 0)

    def test_coupled_bond_and_choke(self):
        y = torch.tensor(
            [[3 + 1j, -1 + 0.3j, 0.7j], [-1 + 0.3j, 4, 0.5],
             [0.7j, 0.5, 2 - 0.4j]], dtype=torch.complex128,
        ) / 100
        zc, theta, vs, zs = 50, 0.61, 2 - 0.4j, 12 + 5j
        zb, choke = 8 - 3j, 25 + 15j
        drive = dict(zc=zc, theta=theta, vs=vs, zs=zs)
        result = coax.solve(y, **drive, bond_ohm=zb, choke_ohm=choke)
        # Eliminate V3, then drive the reduced circuit with unit input current.
        v3_per_v12 = -choke * y[2, :2] / (1 + choke * y[2, 2])
        reduced_y = y[:2, :2] + torch.outer(y[:2, 2], v3_per_v12)
        c, s = math.cos(theta), 1j * math.sin(theta)
        current_drive = torch.stack((
            c * reduced_y[0] + y.new_tensor([s / zc, 0]),
            reduced_y[1] + y.new_tensor([0, 1 / zb]),
        ))
        v12 = torch.linalg.solve(current_drive, y.new_tensor([1, -1]))
        expected_z = c * v12[0] + zc * s * (reduced_y[0] @ v12) - v12[1]
        expected_i = vs / (zs + expected_z)
        unit_voltage = torch.cat((v12, (v3_per_v12 @ v12).reshape(1)))
        torch.testing.assert_close(result.input_impedance, expected_z)
        torch.testing.assert_close(result.input_current, expected_i)
        torch.testing.assert_close(result.voltage, unit_voltage * expected_i)
        torch.testing.assert_close(
            result.bond_power, abs(result.voltage[1])**2 * (1 / zb).real / 2,
        )
        torch.testing.assert_close(
            result.choke_power, abs(result.voltage[2])**2 * (1 / choke).real / 2,
        )
        powers = (result.accepted_power, result.source_series_power,
                  result.bond_power, result.choke_power)
        torch.testing.assert_close(sum(powers), (vs * expected_i.conj()).real / 2)

        ideal = coax.solve(y, **drive, choke_ohm=choke)
        near = coax.solve(y, **drive, bond_ohm=1e-9 * (1 + 1j), choke_ohm=choke)
        torch.testing.assert_close(near.voltage, ideal.voltage, atol=1e-9, rtol=1e-9)
        torch.testing.assert_close(near.input_impedance, ideal.input_impedance)
        reduced = coax.solve(reduced_y, **drive)
        torch.testing.assert_close(ideal.voltage[:2], reduced.voltage)

    def test_gradients(self):
        y = (torch.eye(2, dtype=torch.complex128) / 50).requires_grad_()
        zc, theta, vs, zs = [
            torch.tensor(value, dtype=torch.float64, requires_grad=True)
            for value in (45, 0.3, 1, 10)
        ]

        def power(y, zc, theta, vs, zs):
            return coax.solve(y, zc=zc, theta=theta, vs=vs, zs=zs,
                              bond_ohm=None).accepted_power

        self.assertTrue(torch.autograd.gradcheck(power, (y, zc, theta, vs, zs)))

        y3 = torch.full((3, 3), 0.003, dtype=y.dtype) + torch.eye(3, dtype=y.dtype) / 50
        zb, choke = y.new_tensor([8 - 3j, 25 + 15j]).requires_grad_().unbind()

        def termination_powers(zb, choke):
            result = coax.solve(y3, zc=50, theta=0.3, bond_ohm=zb, choke_ohm=choke)
            return torch.stack((result.accepted_power, result.bond_power, result.choke_power))

        self.assertTrue(torch.autograd.gradcheck(termination_powers, (zb, choke)))

    def test_open_input_and_invalid_inputs(self):
        y = torch.diag(torch.tensor([0, 0.02], dtype=torch.complex128))
        result = coax.solve(y, zc=50, theta=0, bond_ohm=None)
        self.assertEqual(result.input_current.item(), 0)
        self.assertEqual(result.input_impedance.item(), complex(math.inf))
        self.assertEqual(result.voltage.tolist(), [1, 0])

        for invalid_y in (y[0], y.real, y * math.nan, torch.zeros_like(y)):
            with self.assertRaises(ValueError):
                coax.solve(invalid_y, zc=50, theta=0, bond_ohm=None)
        y = torch.eye(2, dtype=y.dtype) / 50
        y3 = torch.eye(3, dtype=y.dtype) / 50
        for invalid in (
            dict(zc=0), dict(zc=-1), dict(zc=1j), dict(theta=1j),
            dict(theta=[0]), dict(theta=math.inf), dict(vs=math.nan), dict(zs=True),
            dict(bond_ohm=-1), dict(bond_ohm=math.inf), dict(choke_ohm=0),
            dict(y=y3), dict(y=y3[:2]), dict(y=y3, choke_ohm=-1),
            dict(y=y3, choke_ohm=complex(5, math.nan)),
        ):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                coax.solve(**(dict(y=y, zc=50, theta=0) | invalid))
