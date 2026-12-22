"""Independent checks for the like-for-like test-function experiments."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from compatibility.validation.mesh.fixtures import cases
from compatibility.validation.mesh.theory import account, E_SCALE
from compatibility.validation.mesh.thin_wire import dyadic
from experiments.galerkin import observe, sinusoidal
from experiments.galerkin.meshes import dipole, feeder
from antsolve.kernels import NEC2, Plan


class SinusoidalTests(unittest.TestCase):
    def test_segment_fields_against_direct_dyad(self):
        # Non-midpoint observations, transverse and axial projections. This
        # also stresses the 2000:1 length-radius ratio at the doublet ends.
        for model in (cases()["bend"], cases()["parallel_lines"], feeder(1).model):
            plan = Plan(model)
            g = plan.geometry()
            local = 0.235 * g.length
            field = sinusoidal._response(g, slice(None), local[:, None], 8)[:, 0]
            points = g.center + g.direction * local[:, None]
            for i, abc in enumerate(((1, 0, 0), (0, 1, 0), (-1, 0, 1))):
                test = tuple(x * torch.ones_like(g.length) for x in abc)
                value = dyadic(g, test, points.numpy(), 20, centers=True)
                axial = np.einsum("ijk,ik->ij", value, g.direction.numpy())
                expected = -E_SCALE * g.wavelength.item() * axial
                np.testing.assert_allclose(field[:, :, i].numpy(), expected, atol=1e-8, rtol=2e-9)

    def test_center_basis_and_work_identity(self):
        for model in (dipole(8, 3).model, cases()["bend"], feeder(1).model):
            plan = Plan(model)
            g = plan.geometry()
            trial = sinusoidal._trial(plan, g)
            torch.testing.assert_close(trial[:, 0].diagonal(), torch.ones_like(plan.voltage))
            point = sinusoidal.solve(plan, g, testing="center")
            center_work, _, _ = account(plan, g, point.abc, 12)
            self.assertLess(abs(center_work["center_W"]), 1e-10)
            result = sinusoidal.solve(plan, g)
            integral, _, _ = account(plan, g, result.abc, 12)
            # Independent numerical integration evaluates the residual work.
            keys = ("center_W", "variation_drive_W", "variation_passive_W")
            self.assertLess(abs(sum(integral[k] for k in keys)), 1e-10)
            self.assertGreater(abs(sum(center_work[k] for k in keys)), 1e-6)
            self.assertLess(
                ((result.matrix - result.matrix.T).norm() / result.matrix.norm()).item(), 1e-10
            )
            a, _, c = result.abc
            work = plan.voltage.conj() @ (a + c * torch.sinc(g.length * NEC2.two_pi / (2 * pi)))
            torch.testing.assert_close(work, torch.vdot(result.rhs, result.coeff))
            self.assertGreater(work.real.item(), 0)

    def test_source_projection_and_frequency_derivative(self):
        plan = Plan(dipole(10, 3, move="drive").model)

        def reactance(mhz):
            g = plan.geometry(frequency_hz=mhz * 1e6)
            out = sinusoidal.solve(plan, g)
            return (1 / torch.vdot(out.rhs, out.coeff)).imag

        freq = torch.tensor(285.0, dtype=torch.float64, requires_grad=True)
        (grad,) = torch.autograd.grad(reactance(freq), freq)
        step = 0.001
        fd = (reactance(285 + step) - reactance(285 - step)) / (2 * step)
        torch.testing.assert_close(grad, fd, rtol=5e-7, atol=1e-8)

    def test_restrictions(self):
        m = cases()["half"]
        for model in (
            replace(m, ground=1),
            replace(m, ek=True),
            replace(m, loads=((0, 1, 1, 1, 10.0, 0.0, 0.0),)),
        ):
            plan = Plan(model)
            with self.assertRaises(ValueError):
                sinusoidal.solve(plan, plan.geometry())
        plan = Plan(dipole().model)
        with self.assertRaises(ValueError):
            sinusoidal.solve(plan, plan.geometry(radii=[0.001, 0.001, 0.002]))
        with self.assertRaises(ValueError):
            sinusoidal.solve(plan, plan.geometry(), testing="typo")


class ReadoutTests(unittest.TestCase):
    def test_far_field_by_spatial_quadrature(self):
        rng = np.random.default_rng(38)
        k = NEC2.two_pi
        g = Plan(cases()["bend"]).geometry()
        angle = np.array([0.0, pi / 3, pi / 2, pi / 2 - 1e-7, pi])
        az = np.array([0.2, 0.5, 0.0, pi / 2, 2.0])
        st, ct, cp, sp = np.sin(angle), np.cos(angle), np.cos(az), np.sin(az)
        ray = np.stack((st * cp, st * sp, ct), axis=-1)
        transverse = np.stack(
            (np.stack((ct * cp, ct * sp, -st), axis=-1), np.stack((-sp, cp, 0 * sp), axis=-1)),
            axis=1,
        )
        x, w = np.polynomial.legendre.leggauss(12)
        for kind in ("abc", "linear", "tube"):
            n = len(g.length)
            current = rng.standard_normal((3, n)) + 1j * rng.standard_normal((3, n))
            abc = tuple(torch.as_tensor(v) for v in current)
            endpoints = torch.stack(abc[:2], dim=1)
            args = (
                dict(abc=abc) if kind == "abc" else dict(endpoints=endpoints, tube=kind == "tube")
            )
            calculated = observe.field(g, angle, az, **args).numpy()
            direct = np.zeros_like(calculated)
            for j in range(n):
                length, radius = g.length[j].item(), g.radius[j].item()
                s = x * length / 2
                a, b, c = current[:, j]
                axial = (
                    (a + b * np.sin(k * s) + c * np.cos(k * s))
                    if kind == "abc"
                    else (a * (1 - x) + b * (1 + x)) / 2
                )
                t = g.direction[j].numpy()
                r = g.center[j].numpy() + s[:, None] * t
                q = np.arange(16) * pi / 8
                y = np.asarray([0, 1, 0])
                offset = radius * (np.cos(q)[:, None] * y + np.sin(q)[:, None] * np.cross(t, y))
                points = r[:, None, :] + (offset if kind == "tube" else 0)
                avg = np.exp(1j * k * (points @ ray.T)).mean(axis=1)
                weight = ((axial * w) @ avg) * length / 2
                direct += (transverse @ t) * weight[:, None]
            direct *= -1j * NEC2.eta * k / (4 * pi)
            np.testing.assert_allclose(calculated, direct, atol=5e-13, rtol=1e-12)

    def test_historical_normalization_and_both_ports(self):
        p = Plan(dipole(24).model)
        g = p.geometry()
        abc = p.solve(g)[-1]
        e = observe.field(g, [pi / 2, pi / 4], [0, 0], abc=abc)
        historical = torch.stack(p.field(g, abc, [pi / 2, pi / 4], [0, 0]), -1)
        torch.testing.assert_close(
            e, historical * (NEC2.eta / (4 * pi * NEC2.radiation_scale)), rtol=1e-10, atol=1e-12
        )
        obs = observe.metrics(p, g, abc=abc)
        self.assertAlmostEqual(obs["center_r_ohm"], 84.02802093, places=6)
        self.assertAlmostEqual(obs["r_ohm"], 84.001341, places=5)
        self.assertAlmostEqual(obs["defect_pp"], 1.260208, places=5)
        self.assertAlmostEqual(obs["radiated_w"], obs["radiated12_w"], places=13)
