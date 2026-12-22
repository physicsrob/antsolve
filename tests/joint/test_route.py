"""Swept conductors, independently prescribed currents and reciprocal measurements."""

from dataclasses import replace
from math import factorial, pi
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import fields, power, round
from antsolve.solvers.joint.types import Currents, ETA

from .fixtures import tile


def _elbow(k):
    """Two eighth turns with mean and nonuniform longitudinal and hoop currents.

    Build the expected surface independently, using the polar angle of
    the centerline and an analytic circumferential antiderivative.
    """
    radius, a = 0.08, 0.008
    path = round.Path((0, 0, -radius), (0, 0, 1), (1, 0, 0))
    tube = path.arc(radius, (1, 0, 0), 2).tube(a, m=2)
    shift = torch.tensor([0.01, 0.02, -0.03], dtype=torch.float64)
    joint = [0.2j, 0.8, 0, 0, 0.3 - 0.1j]
    loops = [[0.5j, 1, 0, 0, 2j], [0.2, 0.4j, 0, 0, 8]]
    bubble = [0.3, 0.2j]
    j = torch.tensor([*joint, *loops[0], *loops[1], *bubble], dtype=torch.complex128)
    body = Currents(tube, shift, j)

    x, w = np.polynomial.legendre.leggauss(30)
    phi = np.arange(48)[None, :] * (2 * pi / 48)
    u = (1 + x[:, None]) / 2
    length = radius * pi / 4
    positions, moments = [], []
    for i in range(2):
        angle = (i + u) * pi / 4
        sn, cs = np.sin(angle), np.cos(angle)
        zero = np.zeros_like(u)
        t = np.stack((sn, zero, cs), axis=-1)
        e = np.stack((cs, zero, -sn), axis=-1)
        f = np.array([0, 1, 0])
        c = radius * np.stack((1 - cs, zero, sn - 1), axis=-1)
        radial = np.cos(phi)[..., None] * e + np.sin(phi)[..., None] * f
        tangent = np.cos(phi)[..., None] * f - np.sin(phi)[..., None] * e
        h = 1 - (a / radius) * np.cos(phi)
        end = joint[0] + joint[1] * np.cos(phi) + joint[4] * np.sin(2 * phi)
        axial = (u if i == 0 else 1 - u) * end + 4 * u * (1 - u) * bubble[i]
        rate = (1 - 2 * i) / length
        v = loops[i]
        hoop = (
            v[0]
            + a * (k * v[1] - rate * joint[1]) * np.sin(phi)
            - a * (k * v[4] - rate * joint[4]) * np.cos(2 * phi) / 2
        )
        current = t * (axial * h)[..., None] + tangent * hoop[..., None]
        positions.append(c + a * radial + shift.numpy())
        moments.append(current * (w * length / (2 * phi.size))[:, None, None])
    return body, np.vstack(positions).reshape(-1, 3), np.vstack(moments).reshape(-1, 3)


class Radiation(unittest.TestCase):
    def test_broadside_harmonics_on_a_straight_tube(self):
        # A unit triangular axial pulse with cos(m phi) has an exact
        # broadside transform L i^m J_m(ka), where L is the half length.
        a, length = 0.03, 0.08
        k = 5 / a
        for m in (0, 9):
            path = round.Path((0, 0, -length), (0, 0, 1), (1, 0, 0))
            t = path.line(2 * length, 2).tube(a, m=m)
            j = torch.zeros(t.n, dtype=torch.complex128)
            order = 2 * m - 1 if m else 0
            j[order] = 1
            if m:
                # Set div/k to the axial derivative so the hoop component vanishes.
                stride = 2 * m + 1
                j[stride + order] = 1 / (length * k)
                j[2 * stride + order] = -1 / (length * k)
            b = Currents(t, torch.zeros(3, dtype=torch.float64), j)
            value = fields.far((b,), k, [[1, 0, 0]])[0, 2].item()
            bessel = sum(
                (-1) ** i * (k * a / 2) ** (2 * i + m) / (factorial(i) * factorial(m + i))
                for i in range(32)
            )
            expected = (-1j * k * ETA / (4 * pi)) * length * 1j**m * bessel
            self.assertLess(abs(value / expected - 1), 1e-12)

    def test_bend_and_reciprocal_test(self):
        k = 13.0
        b, x, j = _elbow(k)
        n = np.array([2, -1, 2]) / 3
        p = np.array([1 + 1j, 2, -1j])
        moment = np.exp(1j * k * (x @ n)) @ j
        scale = -1j * k * ETA / (4 * pi)
        reference = scale * (moment - n * (n @ moment))
        with torch.device("meta"):
            far = fields.far((b,), k, [n])[0]
            test = fields.incident(b.surface, k, b.shift, n, p)
        np.testing.assert_allclose(far.numpy(), reference, rtol=1e-12)
        np.testing.assert_allclose((test @ b.j).item(), p @ moment, rtol=1e-12)

    def test_shift_current_and_direction(self):
        b, _, _ = _elbow(3.0)
        foil = Currents(tile(), b.shift, b.j[:1])

        def project(x):
            angle, translation = x
            n = torch.stack((angle.sin(), 0.0 * angle, angle.cos()))
            p = torch.stack((angle.cos(), 0.3j * angle, -angle.sin()))
            c = replace(b, j=b.j * (1 + 1j * translation), shift=b.shift * translation)
            tx = fields.far((c, foil), 3.0, n[None])[0] @ p
            test = fields.incident(c.surface, 3.0, c.shift, n, p)
            return torch.view_as_real(torch.stack((tx, test @ c.j)))

        x = torch.tensor([0.25, 0.5], dtype=torch.float64)
        got = torch.func.jacfwd(project)(x)
        reverse = torch.func.jacrev(project)(x)
        torch.testing.assert_close(got, reverse, atol=3e-12, rtol=3e-12)
        h = 1e-5
        fd = [
            (project(x + dx) - project(x - dx)) / (2 * h) for dx in h * torch.eye(2, dtype=x.dtype)
        ]
        torch.testing.assert_close(got, torch.stack(fd, dim=-1), atol=2e-9, rtol=2e-9)

    def test_no_magnetic_current_on_metal(self):
        b, _, _ = _elbow(3.0)
        with self.assertRaisesRegex(ValueError, "electric"):
            fields.far((replace(b, m=b.j),), 3.0, [[1, 0, 0]])
        with self.assertRaisesRegex(ValueError, "conductor"):
            fields.incident(b.surface, 3.0, b.shift, [1, 0, 0], [0, 1, 0], dielectric=True)


class Exterior(unittest.TestCase):
    def _dyad(self, k, points):
        # Differentiate the Green function twice and never use the charge map.
        b, x, j = _elbow(k)
        e, h = fields.near((b,), k, points)
        for i, point in enumerate(points):
            r = point - x
            distance = np.linalg.norm(r, axis=1)[:, None]
            n = r / distance
            g = np.exp(-1j * k * distance) / (4 * pi * distance)
            c = (1 + 1j * k * distance) / (k * distance) ** 2
            longitudinal = n * (n * j).sum(axis=1, keepdims=True)
            electric = -1j * k * ETA * (g * ((1 - c) * j + (3 * c - 1) * longitudinal)).sum(axis=0)
            magnetic = -(g * (1j * k + 1 / distance) * np.cross(n, j)).sum(axis=0)
            for result, target in ((e[i], electric), (h[i], magnetic)):
                relative = np.linalg.norm(result.numpy() - target) / np.linalg.norm(target)
                self.assertLess(relative, 2e-11)

    def test_bend_against_full_electric_dyad(self):
        self._dyad(13.0, np.array([[-0.04, 0.07, 0.03], [0.16, -0.03, -0.13]]))
        # Even a distant observation can resolve rapid angular phase variation.
        self._dyad(175.0, np.array([[40.0, 0.2, -0.2], [0.0, 40.0, -0.02]]))

    def test_flux_of_prescribed_bend_current(self):
        k = 13.0
        b, _, _ = _elbow(k)
        outgoing = power.radiated((b,), k, order=12)
        incoming = power.flux((b,), k, (0.05, 0.02, -0.07), 0.24, order=14)
        self.assertLess(abs((incoming / outgoing).item() + 1), 2e-6)

    def test_hollow_axis_and_jump_across_metal(self):
        a, k = 0.003, 1.0
        t = round.Path((0, 0, -0.12), (0, 0, 1)).line(0.24, 1).tube(a, m=1)
        # Unit aH is a uniform azimuthal current density 1/(2 pi a).
        j = torch.tensor([1, 0, 0, 0], dtype=torch.complex128)
        b = Currents(t, torch.zeros(3, dtype=torch.float64), j)
        eps = 1e-6
        points = [[a * (1 + eps), 0, 0], [a * (1 - eps), 0, 0], [0, 0, 0], [0, 0, 0.12 + a]]
        e, h = fields.near((b,), k, points)
        jump = (h[1, 2] - h[0, 2]).item() * (2 * pi * a)
        self.assertAlmostEqual(abs(jump - 1), 0, places=7)
        # The end is open, including a point one radius beyond the rim center.
        self.assertGreater(h[3, 2].real.item(), 0)
        np.testing.assert_allclose(e[2:].numpy(), 0, atol=2e-11)
        with self.assertRaisesRegex(ValueError, "on a round"):
            fields.near((b,), k, [[a, 0, 0.04]])
        with self.assertRaisesRegex(ValueError, "no_grad"):
            fields.near((replace(b, j=j.requires_grad_()),), k, points)
