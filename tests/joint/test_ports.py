"""Voltage testing and peak-phasor power for independent drive regions."""

import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, mesh, metal, ports, sheet


def band(body, z, sign=1):
    field = np.zeros_like(body.triangles, dtype=float)
    active = np.abs(body.xyz[:, :, 2].mean(axis=1) - z) < 0.05
    field[active, 2] = sign * 10.0
    return Port(body, field)


class Regions(unittest.TestCase):
    def test_order_and_identity(self):
        a, b, passive = (sheet((0, 0, 0), 0.3, 3, graded=False) for _ in range(3))
        regions = (band(a, -0.1), band(b, 0), band(a, 0.1, -1))
        self.assertEqual(ports.layout(regions[0]), ((regions[0],), (a,), (0,)))
        owners = (0, 1, 0)
        self.assertEqual(ports.layout(list(regions)), (regions, (a, b), owners))
        # Even coincident meshes may have distinct translations in the solve.
        bodies = tuple(map(mesh.snapshot, (a, b, passive)))
        blocks = ports.drives(regions, owners, bodies)
        for body_index, block in enumerate(blocks):
            self.assertEqual(block.shape, (bodies[body_index].n, 3))
            for column, region in enumerate(regions):
                expected = metal.drive(region) if body_index == owners[column] else 0
                np.testing.assert_array_equal(block[:, column].numpy(), expected)
        regions[0].drive[:] = 0
        self.assertTrue(blocks[0][:, 0].any())

    def test_invalid_region(self):
        a = sheet((0, 0, 0), 0.3, 3, graded=False)
        port = band(a, 0)
        for invalid in (None, a, [], (port, None)):
            with self.assertRaises(TypeError):
                ports.layout(invalid)
        with self.assertRaisesRegex(ValueError, "port 2.*projection"):
            ports.drives((port, band(a, 1)), (0, 0), (a,))
        for invalid in (np.ones((a.n, 1)), np.full(a.n, np.inf)):
            with self.assertRaises(ValueError):
                ports.drives((port,), (0,), (a,), test=lambda p: invalid)

    def test_voltage_shape_and_gradient(self):
        for value in (0.5j, [0.5j]):
            self.assertEqual(ports.voltage(value, 1).shape, ())
            self.assertEqual(ports.voltage(value, 1).item(), 0.5j)
        self.assertEqual(ports.voltage(0, 2).tolist(), [0j, 0j])
        for invalid in (1.0, [2.0], [[1, 2]], [0, np.nan], [1, False]):
            with self.assertRaises(ValueError):
                ports.voltage(invalid, 2)
        v = torch.tensor(0.75j, dtype=torch.complex128, requires_grad=True)
        applied = ports.voltage([v, -0.25], 2)
        with torch.no_grad():
            v.zero_()
        self.assertEqual(applied.tolist(), [0.75j, -0.25])
        ports.accepted(applied, applied).backward()
        self.assertEqual(v.grad.item(), 0.75j)

    def test_reaction_and_work(self):
        b = torch.tensor([[1, -2], [3, 0], [0, 1]], dtype=torch.complex128)
        x = torch.tensor([[0.1j, -2], [2 + 2j, 0], [0.25, 1j]], dtype=b.dtype)
        blocks = b[:2], b[2:]
        voltage = ports.voltage([-1j, 2 + 1j], 2)
        y = ports.measure(blocks, (x[:2], x[2:], 100 * x))
        torch.testing.assert_close(y, b.T @ x)
        current = x @ voltage
        amp = ports.measure(blocks, (current[:2], current[2:]))
        torch.testing.assert_close(amp, y @ voltage)
        work = torch.vdot(current, b @ voltage).real / 2
        torch.testing.assert_close(ports.accepted(voltage, amp), work)
        self.assertEqual(ports.measure((b[:, :1],), (current,)).shape, ())
        self.assertEqual(ports.measure((b[:, :1],), (x[:, :1],)).shape, (1, 1))


class CoupledPorts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        a = sheet((0, 0, 0), 0.2, 2, graded=False)
        b = sheet((0.06, 0.01, 0), 0.2, 2, graded=False)
        cls.regions = (band(a, -0.05), band(b, -0.05), band(a, 0.05, -1))
        cls.settings = dict(frequency_hz=300e6, order=8)
        cls.model = DefaultSolver().prepare_surfaces(cls.regions, **cls.settings)

    def test_matrix_matches_three_direct_solves(self):
        y = self.model.admittance_matrix()
        self.assertEqual(y.shape, (3, 3))
        torch.testing.assert_close(y, y.T, atol=1e-13, rtol=1e-10)
        self.assertGreater(torch.linalg.eigvalsh(y.real)[0].item(), 0)
        # Two feeds on the same conductor share its mesh. Removing a
        # third piece of metal must preserve every terminal.
        extra = sheet((-0.1, 0, 0), 0.2, 2)
        plus = DefaultSolver().prepare_surfaces(self.regions, passive_metals=(extra,), **self.settings)
        restored = plus.without_passive_metals()
        self.assertEqual(plus.unknowns - restored.unknowns, extra.n)
        torch.testing.assert_close(restored.admittance_matrix(), y)
        # Rebuild each single-feed problem with the other metal passive.
        for i, region in enumerate(self.regions):
            other = self.regions[0 if i == 1 else 1].surface
            reference = DefaultSolver().solve_surfaces(region, sheets=(other,), **self.settings)
            for j, probe in enumerate(self.regions):
                body = reference.currents[int(probe.surface is other)]
                measured = metal.drive(probe) @ body.j.numpy()
                self.assertAlmostEqual(y[j, i].item(), measured, places=12)

    def test_live_complex_drive_and_reception(self):
        y = self.model.admittance_matrix()
        v = torch.tensor([1, 0.7j, -0.4 + 0.2j], dtype=y.dtype, requires_grad=True)
        tx = self.model.solve(voltage=v)
        torch.testing.assert_close(tx.current, y @ v)
        tx.accepted_power.backward()
        torch.testing.assert_close(v.grad, (y + y.mH) @ v / 2)
        with self.assertRaisesRegex(ValueError, "admittance_matrix"):
            _ = tx.impedance
        with self.assertRaisesRegex(ValueError, "voltage"):
            self.model.solve()
        rx = self.model.solve(voltage=0, incident=((1, 0, 0), (0, 0, 1)))
        self.assertEqual(rx.voltage.shape, (3,))
        self.assertEqual(rx.accepted_power.item(), 0)
        for i, region in enumerate(self.regions):
            body = rx.currents[int(i == 1)]
            self.assertAlmostEqual(rx.current[i].item(), metal.drive(region) @ body.j.numpy())

    def test_moving_one_metal_moves_all_its_ports(self):
        def response(x):
            y = self.model.admittance_matrix(shifts=[(x, 0, 0), (0, 0, 0)])
            return (y[0, 1] + 0.4j * y[2, 1]).real

        x = torch.zeros((), dtype=torch.float64, requires_grad=True)
        response(x).backward()
        h = 1e-6
        slope = (response(h) - response(-h)) / (2 * h)
        self.assertGreater(slope.abs().item(), 1e-8)
        torch.testing.assert_close(x.grad, slope, atol=1e-10, rtol=1e-5)
