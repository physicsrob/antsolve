"""Coherent radiation, reception and transmission at a planar interface."""

import cmath
from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from necneo.solvers.joint import _sky, fields, mesh, power, round
from necneo.solvers.joint.types import Currents, ETA, K_PER_HZ

from .fixtures import tile

K = K_PER_HZ * 300e6
SOIL = 13 - 1j * 59.96 * (299.8 / 300) * 0.005
SEA = 81 - 1j * 59.96 * (299.8 / 300) * 5


def panel():
    unit = tile()
    patch = mesh.surface(0.015 * unit.points, unit.triangles)
    shift = torch.tensor([-0.017, -0.012, 0.012], dtype=torch.float64)
    return Currents(patch, shift, torch.ones(1, dtype=torch.complex128))


def elbow():
    path = round.Path((0, 0, 0), (0, 0, 1))
    tube = path.arc(0.04, (1, 0, 0), 2).tube(0.002, m=1)
    shift = torch.tensor([0.027, 0.014, 0.075], dtype=torch.float64)
    j = torch.linspace(-0.2, 0.5, tube.n, dtype=torch.float64)
    return Currents(tube, shift, torch.complex(j, j.flip(0)))


class Sky(unittest.TestCase):
    def test_incidence_te_tm_and_poles(self):
        # For arrival n the reflected polarization is in the plane
        # transverse to (nx, ny, -nz). Test both phases at once.
        for mu, phi in ((1, 0.76), (0.4, 1.2), (0.95, 4.1), (0.0, 2.9)):
            u = np.sqrt(1 - mu**2)
            d = np.array([np.cos(phi), np.sin(phi), 0])
            z = np.array([0, 0, 1])
            n = u * d + mu * z
            s = np.cross(z, d)
            p = mu * d - u * z
            for eps in (None, 1, 2.4, SOIL, SEA):
                r, e = _sky.reflect(n, s + 1.2j * p, eps)
                if eps is None:
                    rs, rp = -1, 1
                elif eps == 1:
                    rs = rp = 0
                else:
                    v = cmath.sqrt(eps - u**2)
                    rs = (mu - v) / (mu + v)
                    rp = (eps * mu - v) / (eps * mu + v)
                expected = rs * s + 1.2j * rp * (-mu * d - u * z)
                np.testing.assert_allclose(r.numpy(), u * d - mu * z, atol=1e-15)
                np.testing.assert_allclose(e.numpy(), expected, atol=3e-15)
                self.assertLess(abs(r.numpy() @ e.numpy()), 2e-15)

    def test_image_and_horizon(self):
        a = panel()
        mirror = torch.tensor([1, 1, -1], dtype=torch.float64)
        image = Currents(a.surface, a.shift * mirror, -a.j)
        n = [[0, 0, 1], [2 / 3, -1 / 3, 2 / 3], [0.6, 0.8, 0]]
        torch.testing.assert_close(_sky.far((a,), K, None, n), fields.far((a, image), K, n))
        torch.testing.assert_close(_sky.far((a,), K, 1, n), fields.far((a,), K, n))
        self.assertLess(_sky.far((a,), K, SOIL, n)[-1].norm().item(), 1e-14)

    def test_reception_and_polarization(self):
        bodies = (panel(), elbow())
        for n, e in (([0, 0, 1], [1, 1j, 0]), ([2 / 3, -1 / 3, 2 / 3], [1 + 1j, 2, -1j])):
            n, e = fields.wave(n, e)
            ref = _sky.reflect(n, e, SOIL)
            response = sum(
                c.j @ fields.incident(c.surface, K, c.shift, *wave)
                for c in bodies
                for wave in ((n, e), ref)
            )
            f = _sky.far(bodies, K, SOIL, n[None, :])[0]
            self.assertLess(abs(f @ n.to(f.dtype)).item(), 2e-14)
            torch.testing.assert_close(
                f @ e, (-1j * K * ETA / (4 * pi)) * response, atol=2e-13, rtol=2e-11
            )

    def test_direction_derivative_at_zenith(self):
        def amplitude(angle):
            n = torch.stack((angle.sin(), angle * 0, angle.cos()))
            return torch.view_as_real(_sky.far((body,), K, SOIL, n[None, :]))

        body = panel()
        x = torch.tensor(0.0, dtype=torch.float64)
        slope = torch.func.jacrev(amplitude)(x)
        torch.testing.assert_close(torch.func.jacfwd(amplitude)(x), slope, atol=1e-12, rtol=1e-11)
        h = 1e-5
        torch.testing.assert_close(
            slope, (amplitude(x + h) - amplitude(x - h)) / (2 * h), atol=1e-10, rtol=2e-8
        )

    def test_invalid_ground_requests(self):
        body = panel()
        n = [[0, 0, 1]]
        with self.assertRaises(ValueError):
            _sky.far((replace(body, m=body.j),), K, SOIL, n)
        for direction in ([0, 0, -1], [0, 1, 1], [0, float("nan"), 0]):
            with self.assertRaises(ValueError):
                _sky.far((body,), K, SOIL, [direction])
        for eps in (0.5, 1 + 0.1j, torch.tensor(2.0, requires_grad=True)):
            with self.assertRaises(ValueError):
                _sky.far((body,), K, eps, n)


class GroundPower(unittest.TestCase):
    def test_shared_horizontal_phase(self):
        a = panel()
        b = replace(a, shift=a.shift + a.shift.new_tensor([0, 0, 0.05]), j=0.6j * a.j)
        reference = torch.stack(_sky.powers((a, b), K, SOIL, 8))
        delta = torch.tensor([2.0**40, -(2.0**40), 0], dtype=torch.float64)
        pair = tuple(replace(c, shift=c.shift + delta) for c in (a, b))
        torch.testing.assert_close(torch.stack(_sky.powers(pair, K, SOIL, 8)), reference)
        # The phase is still needed when requesting a complex field.
        direction = torch.tensor([[0.6, 0, 0.8]], dtype=torch.float64)
        dx = torch.tensor([0.03, 0.01, 0], dtype=torch.float64)
        moved = _sky.far((replace(a, shift=a.shift + dx),), K, SOIL, direction)
        expected = torch.exp(1j * K * (direction @ dx)) * _sky.far((a,), K, SOIL, direction)
        torch.testing.assert_close(moved, expected, atol=1e-13, rtol=1e-12)

    def test_real_earth_and_limiting_media(self):
        body = panel()
        # Flat unit edge at 12 mm, from the independently integrated transforms
        # in experiments/assembly/ground/evidence.csv, 300 MHz, peak amperes.
        expected = (
            (SOIL, (0.001419231384, 0.004940372533, 0.06901857994)),
            (SEA, (0.000276911792, 0.001196773738, 0.08662113839)),
            (None, (0.000089815742, 0, 0)),
            (1, (0.009871101899, 0.009871101899, 0)),
        )
        for eps, values in expected:
            parts = _sky.powers((body,), K, eps, 10)
            np.testing.assert_allclose([x.item() for x in parts], values, rtol=3e-4, atol=1e-13)
            if eps == 1:
                torch.testing.assert_close(
                    sum(parts), power.radiated((body,), K), rtol=1e-8, atol=1e-12
                )

    def test_coherent_shift_and_current_derivatives(self):
        body = panel()
        zero = torch.zeros((), dtype=torch.float64)
        offset = torch.tensor([0.035, 0.022, 0.025], dtype=zero.dtype)

        def split(x):
            shift = torch.stack((x[0], zero, x[1]))
            j = torch.complex(x[2], x[3]).reshape(1)
            c = replace(body, shift=shift, j=j)
            d = replace(body, shift=offset + 0.25 * shift)
            return torch.stack(_sky.powers((c, d), K, SOIL, 10))

        x = torch.tensor([-0.02, 0.08, -0.5, 0.7], dtype=zero.dtype)
        jac = torch.func.jacrev(split)(x)
        torch.testing.assert_close(jac, torch.func.jacfwd(split)(x), atol=1e-11, rtol=1e-9)
        direction = torch.tensor([-0.2, 0.17, 0.5, -0.9], dtype=zero.dtype)
        step = 2e-6
        centered = (split(x + step * direction) - split(x - step * direction)) / (2 * step)
        torch.testing.assert_close(jac @ direction, centered, atol=1e-8, rtol=2e-5)

    def test_clearance_and_order(self):
        c = panel()
        with self.assertRaisesRegex(ValueError, "ground"):
            _sky.powers((replace(c, shift=c.shift * 0),), K, SOIL, 10)
        with self.assertRaises(ValueError):
            _sky.radiated((c,), K, SOIL, 5)
