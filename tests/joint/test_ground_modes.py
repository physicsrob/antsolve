"""Direct physical checks on the metal transforms used for reflection and flux."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import fields, mesh, round
from antsolve.solvers.joint._ground_modes import transform
from antsolve.solvers.joint._spectrum import Batch
from antsolve.solvers.joint.types import Currents, ETA
from tests.joint.fixtures import tetrahedron, tile


def rays(mu, phi):
    mu, phi = np.broadcast_arrays(np.atleast_1d(mu).astype(complex), phi)
    n = len(mu)
    d = np.column_stack((np.cos(phi), np.sin(phi)))
    u = np.sqrt((1 - mu**2).real)
    return Batch(mu, u, d, np.ones(n), np.arange(n), bool(mu.imag.any()))


def vectors(batch):
    wave = np.column_stack((batch.u[:, None] * batch.d, -batch.mu))
    s = np.cross([0.0, 0.0, 1.0], np.column_stack((batch.d, np.zeros(len(batch.u)))))
    return wave, np.stack((s, np.cross(s, wave)), axis=1)


def turn(scale=1.0, m=3):
    return (
        round.Path((0.0, 0.0, 0.015 * scale), (1.0, 0.0, 0.0), (0.0, 3.0, 4.0))
        .line(0.04 * scale, 1)
        .arc(0.025 * scale, (0.0, 1.0, 1.0), 1)
        .tube(0.008 * scale, m=m)
    )


def sheet(scale=1.0):
    points = np.array([[0, 0, 9], [40, 0, 9], [40, 38, 9], [0, 38, 14], [18, 15, 10]], float)
    return mesh.surface(points * (0.001 * scale), [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])


def direct_sheet(body, k, shift, batch, order=24):
    # Integrate each signed unit-flux function in physical coordinates
    # on a collapsed square, including a vertex pair with identical phase.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    x, y = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2)
    weight = (np.outer(weights, weights) * x / 4).ravel()
    bary = np.column_stack(((1 - x).ravel(), (x * (1 - y)).ravel(), (x * y).ravel()))
    wave, pol = vectors(batch)
    out = np.zeros((len(wave), 2, body.n), complex)
    for triangle, indices in zip(body.xyz, body.mapping, strict=True):
        points = bary @ triangle
        phase = np.exp(1j * k * (wave @ (points + shift).T)) * weight
        for vertex, label in zip(triangle, indices, strict=True):
            if label:
                integral = phase @ (points - vertex)
                value = (integral[:, None, :] * pol).sum(-1)
                out[:, :, abs(label) - 1] += np.sign(label) * value
    return out


def direct_tube(tube, k, shift, batch, order=24, angles=64):
    # Direct area quadrature of every vector shape, with trigonometric
    # basis functions at physical ring samples. No Fourier recurrences.
    wave, pol = vectors(batch)
    x, w = np.polynomial.legendre.leggauss(order)
    t = (1 + x[:, None]) / 2
    phi = 2 * pi * np.arange(angles) / angles
    c, s = np.cos(phi), np.sin(phi)
    f = [np.ones(angles)]
    for j in range(1, tube.m + 1):
        f.extend([np.cos(j * phi), np.sin(j * phi)])
    modes = np.stack(f, axis=-1)
    v, _ = round.maps(tube, k)
    v = v.reshape(tube.panels, -1, tube.n)
    out = np.zeros((len(wave), 2, tube.n), complex)
    for i in range(tube.panels):
        p, tangent, e1, e2 = tube.frame(i, t)
        points = p + tube.a * (c[:, None] * e1 + s[:, None] * e2)
        hoop = c[:, None] * e2 - s[:, None] * e1
        metric = 1 - tube.a * (tube.curvature[i] @ np.stack((c, s)))
        axial = metric[:, None] * tangent
        phase = np.exp(1j * k * np.einsum("nd,xyd->nxy", wave, points + shift))
        phase *= (tube.length[i] / (2 * angles)) * w[:, None]
        iw = np.einsum("nxy,xyd,npd->npxy", phase, hoop, pol)
        it = np.einsum("nxy,xyd,npd->npxy", phase, axial, pol)
        local = np.concatenate(
            (
                (it * (1 - t)).sum(2) @ modes,
                (it * t).sum(2) @ modes,
                iw.sum(2) @ modes,
                (it * (4 * t * (1 - t))).sum((2, 3))[..., None],
            ),
            axis=-1,
        )
        out += local @ v[i]
    return out


class GroundModes(unittest.TestCase):
    def test_static_limit(self):
        # The square's signed diagonal integrates to (-1,1,0)/3.
        # The only tube coefficient is a 4t(1-t) axial correction.
        tube = round.Path((0, 0, 0), (1, 0, 0)).line(2, 1).tube(0.001, m=0)
        shift = np.array([0.0, 0.0, 0.1])
        b = rays(1.0, 0.0)
        for body, ref in ((tile(), [1 / 3, 1 / 3]), (tube, [0.0, -4 / 3])):
            value = transform(body, 1e-14, shift, b, 10)
            np.testing.assert_allclose(value[0, :, 0], ref, atol=3e-15, rtol=0)

    def test_triangles(self):
        body = sheet()
        k, shift = 35.0, np.array([0.001, -0.15, 0.002])
        for b in (
            rays([0.0, 0.8, 1.0, -0.77], [0.0, 0.7, 1.0, 1.1]),
            rays(-1j * np.array([0.002, 0.3, 1.0, 4.0, 10.0]), [0.0, 1.0, 0.0, 2.0, 1.3]),
        ):
            ref = direct_sheet(body, k, shift, b)
            np.testing.assert_allclose(
                transform(body, k, shift, b, 10), ref, atol=2e-14, rtol=2e-11
            )

    def test_round_turn(self):
        body = turn(m=9)
        k, shift = 32.0, np.array([0.03, -0.05, 0.001])
        # Both sides of the series/periodic switch for the ring integral.
        for b in (
            rays([0.0, -0.6, 0.3, 1.0], [0.0, 1.0, 2.0, 3.0]),
            rays(-1j * np.array([0.2, 2.0, 5.0, 6.0, 12.0]), [0.0, 1.0, 0.0, 2.0, 1.3]),
        ):
            ref = direct_tube(body, k, shift, b, order=32)
            np.testing.assert_allclose(
                transform(body, k, shift, b, 10), ref, atol=2e-14, rtol=2e-11
            )

    def test_decay_over_many_scale_lengths(self):
        # The wrong endpoint convention would overflow exp(2000).
        x, h = 2000.0, 1e-5
        b = replace(rays(-1j * x, 0.0), d=np.array([[0.0, 1.0]]))
        u = b.u.item()
        tube = round.Path((0.0, 0.0, 1.0), (0, 0, -1)).line(1, 1).tube(1e-6, m=0)
        square = tile()
        square = replace(square, points=square.points[:, [0, 2, 1]].copy())
        decay = np.exp(-x * h)
        ring = np.mean(np.cos(u * tube.a * np.cos(np.arange(32) * pi / 16)))
        moment = 1 / x**2 - 2 / x**3
        for body, ref in (
            (tube, [0.0, 4 * u * moment * ring]),
            (square, [0.5 / x - moment, -2 * u * moment]),
        ):
            result = transform(body, 1.0, np.array([0.0, 0.0, h]), b, 10)
            np.testing.assert_allclose(
                result[0, :, 0], decay * np.array(ref), atol=1e-15, rtol=5e-12
            )

    def test_phase_scaling_and_opposite_azimuth(self):
        b = rays(-1j * np.array([1.0, 3.0, 7.0]), [0.0, 1.0, 2.0])
        k, shift = 28.0, np.array([0.04, -0.1, 0.001])
        move = np.array([-0.011, 0.002, 0.008])
        phase = np.exp(1j * k * (vectors(b)[0] @ move))
        for make in (sheet, turn):
            body = make()
            z = transform(body, k, shift, b, 10)
            translated = transform(body, k, shift + move, b, 10)
            scaled = transform(make(1000), k / 1000, shift * 1000, b, 10)
            reversed_ = transform(body, k, shift, replace(b, d=-b.d), 10)
            np.testing.assert_allclose(translated, z * phase[:, None, None], atol=2e-14, rtol=1e-11)
            np.testing.assert_allclose(scaled / 1000, z, atol=2e-14, rtol=1e-11)
            sign = np.array([-1, 1])[:, None]
            np.testing.assert_allclose(reversed_, z.conj() * sign, atol=2e-14, rtol=1e-11)

    def test_opposite_pairs_on_open_and_closed_metal(self):
        # A paired batch may reuse one azimuth by symmetry. Compare with
        # separate direct area integrals including an ordinary closed RWG
        # space, as used for both currents on a dielectric boundary.
        tet = tetrahedron()
        closed = mesh.surface(0.03 * tet.points, tet.triangles, closed=True)
        b = rays(-1j * np.array([0.3, 0.3, 7.0, 7.0]), [0.3, 0.3, 1.2, 1.2])
        b.d[1::2] *= -1
        b = replace(b, opposite=np.arange(4) ^ 1)
        shift = np.array([0.004, -0.003, 0.002])
        for body, direct in ((closed, direct_sheet), (turn(), direct_tube)):
            expected = direct(body, 30.0, shift, b)
            result = transform(body, 30.0, shift, b, 10)
            np.testing.assert_allclose(result, expected, atol=2e-14, rtol=2e-11)

    def test_far_field(self):
        b = rays([1.0, 0.0, 0.6, -0.6, -1.0], [1.0, 2.0, 1.7, 2.1, 0.0])
        k, shift = 38.0, np.array([0.1, -0.2, 0.1])
        wave, pol = vectors(b)
        for body in (sheet(), turn()):
            i = np.arange(body.n)
            coeff = np.sin(i) + 1j * np.cos(0.3 * i)
            current = Currents(body, torch.from_numpy(shift), torch.from_numpy(coeff))
            E = fields.far((current,), k, wave.real).numpy()
            expected = (pol * E[:, None, :]).sum(-1)
            z = transform(body, k, shift, b, 10)
            np.testing.assert_allclose(
                -1j * k * ETA / (4 * pi) * (z @ coeff), expected, atol=1e-10, rtol=1e-10
            )

    def test_bounded_evanescent_support(self):
        tube = round.Path((0.0, 0.0, 0.01), (0, 0, 1)).line(2, 2).tube(0.001, m=0)
        result = transform(tube, 1.0, np.zeros(3), rays(-70j, 0.0), 10)
        # The common endpoint and first bubble are supported on the
        # lower panel. Only the second bubble lives entirely above 1 m.
        self.assertTrue((abs(result[0, 1, :2]) > 1e-9).all())
        np.testing.assert_equal(result[0, :, -1], 0.0)
        # A near-touching horizontal cylinder with an unresolved ring
        # cannot be discarded solely on the height of its axis.
        low = round.Path((0.0, 0.0, 0.0010001), (1, 0, 0)).line(1, 1).tube(0.001, m=0)
        with self.assertRaises(ArithmeticError):
            transform(low, 1.0, np.zeros(3), rays(-1e6j, 0.0), 10)

    def test_snapshot_reuse(self):
        # A user can directly construct a RoundTube wrapping a read-only
        # view of mutable coordinates. Reuse only unchanged geometry.
        fixed = turn()
        origin = fixed.origin.copy()
        view = origin.view()
        view.flags.writeable = False
        body = replace(fixed, origin=view)
        b = rays(-1j * np.array([0.1, 2.0]), [0.1, 0.8])
        shift = np.zeros(3)
        start = transform(body, 35.0, shift, b, 10)
        np.testing.assert_equal(start, transform(body, 35.0, shift, b, 10))
        origin[:, 2] += 0.03
        moved = transform(body, 35.0, shift, b, 10)
        np.testing.assert_allclose(
            moved, start * np.exp(35.0 * b.mu.imag * 0.03)[:, None, None], atol=1e-15
        )
        changed = transform(body, 11.0, shift, b, 10)
        np.testing.assert_allclose(
            changed, direct_tube(body, 11.0, shift, b), atol=1e-14, rtol=1e-11
        )
        origin[0, 1] = np.nan
        with self.assertRaises(ValueError):
            transform(body, 11.0, shift, b, 10)

    def test_unsupported_modes(self):
        shift = np.zeros(3)
        b = rays(-1j, 0.0)
        # This turning arc has two positive endpoints but crosses z=0.
        path = round.Path((0.0, 0.0, 0.025), (1.0, 0.0, -1.0)).arc(0.1, (1.0, 0.0, 1.0), 1)
        for body in (tile(), path.tube(0.001)):
            with self.assertRaises(ValueError):
                transform(body, 3.0, shift, b, 10)
        for invalid in (replace(b, mu=-b.mu), replace(b, u=b.u + 0.1), replace(b, d=b.d * 2)):
            with self.assertRaises(ValueError):
                transform(sheet(), 3.0, shift, invalid, 10)
