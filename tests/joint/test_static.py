"""Optional cancellation of the static K term in vertex-curl pairs."""

from dataclasses import replace
import unittest

import numpy as np
import torch

from antsolve.solvers.joint import gradients, mesh, solid
from antsolve.solvers.joint.assembly import Reactions
from antsolve.solvers.joint.types import ETA, K_PER_HZ
from .fixtures import tetrahedron


def hats(body):
    """Signed edge flux of the surface curl of each nodal hat."""
    v = np.zeros((body.n, len(body.points)))
    for face, labels in zip(body.triangles, body.mapping, strict=True):
        for i, edge in enumerate(labels):
            if edge > 0:
                v[edge - 1, face[(i + 1) % 3]] = 1
                v[edge - 1, face[(i + 2) % 3]] = -1
    return v


class StaticLoops(unittest.TestCase):
    def test_qr_limit_dynamic_coupling_and_work(self):
        body = solid.box((0, 0, 0), (0.53, 0.17, 0.83), (2, 1, 2))
        n = body.n
        v = hats(body)
        # Different gauge and basis than the grounded Laplacian solve.
        q, _ = np.linalg.qr(v[:, :-1])
        p = q @ q.T
        tiny = solid.matrix(body, 1e-8, 1, order=8)
        expected = p @ tiny[:n, n:].real @ p
        self.assertGreater(np.linalg.norm(expected), 1e-3)
        norms = []
        for k in (0.002, 0.02):
            # The one-medium static moment is independent of both k and epsilon.
            args = body, k, 4 - 0.2j
            raw = solid.matrix(*args, order=8)
            corrected = solid.matrix(*args, order=8, loop_correction=True)
            np.testing.assert_allclose(
                raw[:n, n:] - corrected[:n, n:], expected, rtol=0, atol=1e-11
            )
            np.testing.assert_array_equal(raw + raw.conj().T, corrected + corrected.conj().T)
            np.testing.assert_array_equal(corrected[:n, n:], -corrected[n:, :n].T)
            norms.append(np.linalg.norm(v.T @ corrected[:n, n:] @ v))
        self.assertGreater(norms[0], 1e-10)
        self.assertAlmostEqual(norms[1] / norms[0], 100, delta=0.1)

    def test_reject_nonboolean_or_inconsistent_topology(self):
        m = tetrahedron()
        with self.assertRaises(TypeError):
            solid.matrix(m, 1, 1, loop_correction="yes")
        with self.assertRaisesRegex(ValueError, "mapping"):
            solid.matrix(replace(m, mapping=-m.mapping), 1, 1, loop_correction=True)

    def test_torus_preserves_periods(self):
        # The two angle coordinates have periods one. Their wrapped differences
        # are locally gradients, with no globally single-valued scalar.
        turns = np.indices((6, 4)).reshape(2, -1).T / [6, 4]
        u, v = turns.T * (2 * np.pi)
        rho = 1 + 0.35 * np.cos(v)
        points = np.column_stack([rho * np.cos(u), rho * np.sin(u), 0.35 * np.sin(v)])
        a = np.arange(len(points)).reshape(6, 4)
        b = np.roll(a, -1, axis=0)
        c, d = np.roll(b, -1, axis=1), np.roll(a, -1, axis=1)
        faces = np.stack([a, b, c, a, c, d], axis=-1).reshape(-1, 3)
        m = mesh.surface(points, faces, closed=True)
        x = hats(m)
        flux = x @ turns
        flux -= np.round(flux)
        period = flux - x @ np.linalg.lstsq(x, flux, rcond=None)[0]
        self.assertEqual(np.linalg.matrix_rank(period), 2)
        raw = solid.matrix(m, 1e-7, 1, order=8)[: m.n, m.n :]
        fixed = solid.matrix(m, 1e-7, 1, order=8, loop_correction=True)[: m.n, m.n :]
        response = period.T @ raw @ period
        self.assertAlmostEqual(response[0, 1].real, ETA, delta=0.3)
        np.testing.assert_allclose(period.T @ fixed @ period, response, rtol=0, atol=1e-11)
        self.assertLess(np.linalg.norm(x.T @ fixed @ x), 1e-9)

    def test_prepared_solid_uses_the_identity_for_both_material_paths(self):
        body = solid.box((0, 0, 0), (0.53, 0.17, 0.83), (1, 1, 2))
        k = 0.001
        cache = Reactions(k, order=8, mutual_order=6)
        for value in (1.0, 3.3 - 0.1j):
            eps = torch.tensor(value, dtype=torch.complex128)
            raw = solid.matrix(body, k, value, order=8)
            expected = solid.matrix(body, k, value, order=8, loop_correction=True)
            self.assertGreater(np.linalg.norm(expected - raw), 1e-3)
            fixed = cache._solid(body, eps)
            live = cache._solid(body, eps.clone().requires_grad_())
            self.assertTrue(live.requires_grad)
            self.assertEqual(fixed.data_ptr(), cache._solid(body, eps).data_ptr())
            np.testing.assert_array_equal(fixed, expected)
            torch.testing.assert_close(fixed, live, rtol=0, atol=0)

    def test_live_material_through_solve(self):
        m = tetrahedron()
        eps = torch.tensor(2.7 - 0.1j, dtype=torch.complex128)
        rhs = torch.arange(2 * m.n, dtype=torch.float64).to(torch.complex128)

        def solve(material):
            z = gradients.dielectric(m, 0.25, material, order=8, loop_correction=True)
            return torch.linalg.solve(z, rhs)

        direction = torch.tensor(0.8 - 0.6j, dtype=torch.complex128)
        _, tangent = torch.func.jvp(solve, (eps,), (direction,))
        step = 1e-4 * direction
        fd = (solve(eps + step) - solve(eps - step)) / 2e-4
        torch.testing.assert_close(tangent, fd, rtol=1e-6, atol=1e-9)
        _, adjoint = torch.func.vjp(solve, eps)
        seed = rhs * (1 + 1j)
        (grad,) = adjoint(seed)
        torch.testing.assert_close(torch.vdot(seed, tangent).real, (grad.conj() * direction).real)

    def test_71khz_wall_material_slope(self):
        # Source-free two-line TEM field. The exact air-limit slope is
        # -i*k/eta times the volume integral of E.E. See experiments/field/wall.
        m = solid.box((0, 0.301, 2.5), (1.2, 0.15, 2.4), (4, 1, 8))
        k = 71e3 * K_PER_HZ
        pts, w = np.polynomial.legendre.leggauss(14)
        u, v = np.meshgrid((pts + 1) / 2, (pts + 1) / 2, indexing="ij")
        weights = (u * np.outer(w, w) / 4).ravel()
        p = np.stack((1 - u, u * v, u * (1 - v)), axis=-1).reshape(-1, 3) @ m.xyz
        xy = p[..., 0] + 1j * p[..., 1]
        # Encode the two real transverse components as one complex number.
        line = 0.025j
        scale = (0.226**2 - abs(line) ** 2) / (2 * abs(line))
        e = scale * (1 / (xy.conj() + line) - 1 / (xy.conj() - line))
        basis = xy[:, :, None] - (m.xyz[:, None, :, 0] + 1j * m.xyz[:, None, :, 1])
        product = e.conj()[:, :, None] * basis
        phase = weights * np.exp(-1j * k * (p[..., 2] - 2.5))
        fields = np.stack((product.real, product.imag), axis=-1)
        local = np.einsum("fq,fqcd->fcd", phase, fields)
        rhs = np.zeros((m.n, 2), complex)
        np.add.at(rhs, abs(m.mapping) - 1, np.sign(m.mapping)[:, :, None] * local)
        z = solid.matrix(m, k, 1, order=8, loop_correction=True)
        partial = solid.matrix(m, k, 1, order=8, derivative=True, loop_correction=True)
        current = np.linalg.solve(z, rhs.T.ravel())
        sign = np.repeat([1, -1], m.n)
        slope = current @ (sign * (partial @ current))
        exact = -2.3046977337281175e-7j
        self.assertLess(abs(slope / exact - 1), 0.10)
