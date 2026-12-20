"""Voltage testing and peak-phasor power for independent drive regions."""

import unittest

import numpy as np
import torch

from necneo.solvers.joint import Port, mesh, metal, ports, sheet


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
