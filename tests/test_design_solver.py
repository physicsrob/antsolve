"""Public design result semantics. Keep projection and drive bound to a solve."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import numpy as np
import torch

from experiments.design import Point, Soil, Voltage, mesh_for, solve, wire
from experiments.design.antennas import dipole, doublet, yagi
from necneo.kernels import Plan

SOIL = Soil(13, 0.005)
LOOK = dict(azimuth_deg=60, elevation_deg=15)


class DesignResultTests(unittest.TestCase):
    def test_scalar_and_vector_sweep_use_the_same_mesh(self):
        hz = [7.1e6, 14.2e6, 28.4e6]
        layout = doublet()
        sweep = solve(*layout, ground=SOIL, frequency_hz=hz)
        spot = solve(*layout, ground=SOIL, frequency_hz=hz[0])
        self.assertNotEqual(sweep.mesh, spot.mesh)
        self.assertGreater(abs((spot.impedance_ohm - sweep.impedance_ohm[0]).item()), 1.0)
        sample = solve(*layout, ground=SOIL, mesh=sweep.mesh, frequency_hz=hz[0])
        self.assertEqual(sample.impedance_ohm.shape, ())
        self.assertEqual(sample.gain(**LOOK).shape, ())
        self.assertEqual(sweep.gain(**LOOK).shape, (3,))
        torch.testing.assert_close(sample.impedance_ohm, sweep.impedance_ohm[0])
        torch.testing.assert_close(sample.gain(**LOOK), sweep.gain(**LOOK)[0])
        self.assertEqual(sample.ground, SOIL)
        with self.assertRaisesRegex(ValueError, "fixed mesh"):
            solve(*layout, mesh=sweep.mesh, frequency_hz=hz, max_length_m=1.0)

    def test_angle_axes_chunking_and_complex_drive(self):
        wires, v = doublet()
        mesh = mesh_for(wires, v, max_length_m=1.0, drive_parts=3)
        hz = [7.1e6, 14.2e6, 28.4e6]
        scale = -3 + 4j
        s = solve(wires, replace(v, peak_v=scale), ground=SOIL, mesh=mesh, frequency_hz=hz)
        self.assertAlmostEqual(s.voltage_v, scale)
        az = torch.linspace(0, 360, 513, dtype=torch.float64)
        el = torch.tensor([0.0, 15.0, 34.0])[:, None]
        grid = dict(azimuth_deg=az, elevation_deg=el)
        with patch.object(Plan, "solve", side_effect=AssertionError("unexpected solve")):
            fields = s.far_field(**grid)
            gain = s.gain(**grid)
        self.assertEqual(gain.shape, (3, 3, 513))
        self.assertEqual(fields[0].dtype, torch.complex128)
        self.assertEqual(gain.dtype, torch.float64)
        currents = (s._abc[0] + s._abc[2])[:, s._plan.feeds]
        powers = 0.5 * (currents.conj() * s._plan.voltage[s._plan.feeds]).real
        torch.testing.assert_close(powers.sum(-1), s.accepted_power_w)
        for i, f in enumerate(hz):
            ref = solve(wires, v, ground=SOIL, mesh=mesh, frequency_hz=f)
            torch.testing.assert_close(s.impedance_ohm[i], ref.impedance_ohm)
            torch.testing.assert_close(s.feed_current_a[i], scale * ref.feed_current_a)
            torch.testing.assert_close(s.accepted_power_w[i], 25 * ref.accepted_power_w)
            sub = dict(azimuth_deg=az[[0, 511, 512]], elevation_deg=el)
            torch.testing.assert_close(gain[i][:, [0, 511, 512]], ref.gain(**sub))
            for big, small in zip(fields, ref.far_field(**sub), strict=True):
                torch.testing.assert_close(big[i][:, [0, 511, 512]], scale * small)

    def test_geometry_and_frequency_are_owned(self):
        length = torch.tensor(0.50, dtype=torch.float64)
        hz = torch.tensor([299_792_458.0], dtype=torch.float64)
        s = solve(*dipole(length), frequency_hz=hz)
        z, gain = s.impedance_ohm, s.gain(**LOOK)
        length.fill_(0.47)
        hz.zero_()
        s.frequency_hz.zero_()
        s.impedance_ohm.zero_()
        s.feed_current_a.zero_()
        s.far_field(**LOOK)[0].zero_()
        self.assertEqual(s.frequency_hz.tolist(), [299_792_458.0])
        torch.testing.assert_close(s.impedance_ohm, z)
        torch.testing.assert_close(s.gain(**LOOK), gain)
        for key, new in (("ground", SOIL), ("voltage_v", 2), ("mesh", None), ("frequency_hz", hz)):
            with self.subTest(field=key), self.assertRaises(TypeError):
                replace(s, **{key: new})

    def test_angle_and_frequency_tensor_derivatives(self):
        mesh = mesh_for(*yagi(), max_length_m=0.025)

        def observe(x):
            s = solve(*yagi(spacing=x[0]), frequency_hz=[1e6 * x[1], 300e6], mesh=mesh)
            return s.gain(azimuth_deg=x[2], elevation_deg=[x[3], 10])

        x = torch.tensor([0.2, 299.0, 12.0, 15.0], dtype=torch.float64, requires_grad=True)
        self.assertEqual(observe(x).shape, (2, 2))
        self.assertTrue(torch.autograd.gradcheck(observe, x, eps=1e-5, rtol=2e-4))

    def test_cpu_default_and_invalid_inputs(self):
        with torch.device("meta"):
            s = solve(*dipole(), frequency_hz=np.asarray([300e6, 290e6])[::-1])
            self.assertEqual(s.gain(**LOOK).device.type, "cpu")
        for val in (
            True,
            0,
            -1,
            1j,
            "abc",
            [],
            [0],
            [1, False],
            [[1, 2]],
            [1, float("nan")],
            torch.tensor(1, device="meta"),
            torch.tensor([float("inf")]),
        ):
            with self.subTest(frequency=val), self.assertRaises(ValueError):
                solve(*dipole(), frequency_hz=val)
        for az, el in (
            (1, -91),
            (0, 91),
            ([0, 1], [1, 2, 3]),
            ([[1], [1, 2]], 0),
            ([], 0),
            (1j, 0),
            (0, float("nan")),
            ([True, 2], 0),
        ):
            with self.subTest(az=az, el=el), self.assertRaises(ValueError):
                s.far_field(azimuth_deg=az, elevation_deg=el)
        ground = solve(*doublet(), ground=SOIL, frequency_hz=7.1e6)
        with self.assertRaisesRegex(ValueError, "elevation"):
            ground.gain(azimuth_deg=0, elevation_deg=-1)
        bad = torch.full((1,), complex("nan"), dtype=torch.complex128)
        with (
            patch.object(Plan, "field", return_value=(bad, bad)),
            self.assertRaisesRegex(ArithmeticError, "field"),
        ):
            ground.gain(**LOOK)

    def test_signed_passive_counterexample_retains_fields_and_rejects_gain(self):
        a, b = Point(0.22, 0, 0), Point(0.28, 0, 0)
        wires = {
            "lower": wire(Point(0, 0, 0), a, radius=0.001),
            "upper": wire(b, Point(0.5, 0, 0), radius=0.001),
            "passive": wire(Point(0, 0.003, 0), Point(0.5, 0.003, 0), radius=0.001),
        }
        v = Voltage(a, b)

        def sample(n):
            mesh = mesh_for(wires, v, counts={"lower": (7,), "upper": (7,), "passive": (n,)})
            return solve(wires, v, frequency_hz=300e6, mesh=mesh)

        s = sample(9)
        self.assertAlmostEqual(s.accepted_power_w.item(), -0.00961223, places=7)
        self.assertLess(s.impedance_ohm.real, 0)
        self.assertTrue(all(torch.isfinite(t) for t in s.far_field(**LOOK)))
        with self.assertRaisesRegex(ValueError, "positive"):
            s.gain(**LOOK)
        self.assertGreater(sample(15).accepted_power_w, 0)
