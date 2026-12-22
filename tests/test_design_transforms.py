"""Differentiate real wire measurements through fixed cuts with torch.func."""

from dataclasses import replace
import unittest
import warnings

import torch

from experiments.design.antennas import dipole, doublet
from antsolve.design import Soil, mesh_for, solve


class DesignTransformTests(unittest.TestCase):
    def check_derivatives(self, measure, start, direction):
        x = torch.tensor(start, dtype=torch.float64)
        tangent = x.new_tensor(direction)
        live = x.clone().requires_grad_()
        reference = measure(live)
        (slope,) = torch.autograd.grad(reference.mean(), live)
        h = 1e-5
        steps = h * torch.eye(x.numel(), dtype=x.dtype)
        differences = torch.stack(
            [(measure(x + d) - measure(x - d)) / (2 * h) for d in steps], dim=-1
        )

        # PyTorch initializes forward AD with an internal JIT call on first use.
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
            )
            gradient = torch.func.grad(lambda z: measure(z).mean())(x)
            reverse = torch.func.jacrev(measure)(x)
            forward = torch.func.jacfwd(measure)(x)
            value, projected = torch.func.jvp(measure, (x,), (tangent,))

        torch.testing.assert_close(value, reference.detach())
        torch.testing.assert_close(gradient, slope)
        torch.testing.assert_close(forward, reverse)
        torch.testing.assert_close(projected, reverse @ tangent)
        torch.testing.assert_close(reverse, differences, rtol=2e-5, atol=1e-7)

    def test_dipole_length_and_lower_radius(self):
        mesh = mesh_for(*dipole(), max_length_m=0.025)

        def resistance(x, drive_radius=0.001):
            # Lower radius varies in mm. Upper and drive radii stay fixed in metres.
            wires, source = dipole(x[0])
            wires["lower"] = replace(wires["lower"], radius=x[1] * 1e-3)
            s = solve(
                wires, replace(source, radius=drive_radius), mesh=mesh, frequency_hz=299_792_458
            )
            return s.impedance_ohm.real

        self.check_derivatives(resistance, [0.5, 1.0], [0.2, -0.5])
        # Equal starting radii do not say which arm the drive follows.
        x = torch.tensor([0.5, 1.0], dtype=torch.float64)
        for transform in (torch.func.jacrev, torch.func.jacfwd):
            with (
                self.subTest(transform=transform.__name__),
                self.assertRaisesRegex(ValueError, "ambiguous"),
            ):
                transform(lambda z: resistance(z, drive_radius=None))(x)

    def test_gain_per_band_for_arm_length_and_guide_position(self):
        mesh = mesh_for(*doublet(), max_length_m=1)

        def gain(x):
            s = solve(
                *doublet(arm=x[0], guide_x=x[1]),
                mesh=mesh,
                ground=Soil(13, 0.005),
                frequency_hz=(7.1e6, 14.2e6, 28.4e6),
            )
            return s.gain(azimuth_deg=60, elevation_deg=15)

        self.check_derivatives(gain, [10.0, 3.0], [-0.5, 1.0])
