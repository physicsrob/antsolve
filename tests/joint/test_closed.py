"""Periodic round conductors, from ring continuity to measured port currents."""

from dataclasses import replace
from unittest import TestCase

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, TubePath, _resolution, curved, ring_current, round as wire
from antsolve.solvers.joint.types import ETA, K_PER_HZ, Currents

X, Y, Z = np.eye(3)
R, A = 0.006, 0.0009


def square(*, cut=0, refine=1):
    # Start at a line or arc boundary, keeping the physical feed fixed.
    spans = [
        (0.004, X, True),
        (0.018, X, False),
        (R, Y, False),
        (0.04, Y, False),
        (R, -X, False),
        (0.04, -X, False),
        (R, -Y, False),
        (0.04, -Y, False),
        (R, X, False),
        (0.018, X, False),
    ]
    origin, t = -0.002 * X, X
    for length, out, _ in spans[:cut]:
        origin = origin + length * (t if np.array_equal(t, out) else t + out)
        t = out
    path = TubePath(origin, t, Z)
    for length, out, drive in spans[cut:] + spans[:cut]:
        if np.array_equal(t, out):
            path.line(length, refine * (2 if length == 0.04 else 1), drive=drive)
        else:
            path.arc(length, out, refine)
        t = out
    return path


def racetrack(radius, *, split):
    if split:
        path = TubePath(0 * X, X, Z).line(0.008, 2)
    else:
        path = TubePath(-0.008 * X, X, Z).line(0.016, 4)
    path.arc(radius, Y, 1).arc(radius, -X, 1).line(0.016, 2, drive=True)
    path.arc(radius, -Y, 1).arc(radius, X, 1)
    if split:
        path.line(0.008, 2)
    return path.port(A, m=0, closed=True)


def torus_impedance(k):
    """Unit uniform current on a torus, integrated in its two polar angles."""
    x, w = np.polynomial.legendre.leggauss(40)
    u, v = np.ix_((x + 1) / 2, (x + 1) / 2, [0])[:2]
    phi = 2 * np.pi * np.arange(32) / 32
    rho = R + A * np.cos(phi)
    value = 0j
    # Rotation removes one centerline angle. Split the square of the
    # two unsigned angle differences from 0 to pi into two triangles.
    # The Jacobian pi^2 u cancels the singularity at their shared tip.
    for axial, cross in ((u, u * v), (u * v, u)):
        theta, delta = np.pi * axial, np.pi * cross
        radii = rho * (R + A * np.cos(phi + delta))
        distance = 2 * np.sqrt((A * np.sin(delta / 2)) ** 2 + radii * np.sin(theta / 2) ** 2)
        kernel = u * np.cos(theta) * radii * np.exp(-1j * k * distance) / distance
        value += w @ kernel.mean(axis=-1) @ w
    return 1j * k * ETA * np.pi * value / 4


class ClosedRound(TestCase):
    def test_periodic_geometry(self):
        path = square()
        with self.assertRaisesRegex(ValueError, "clearance"):
            path.tube(A)
        port = path.port(A, closed=True)
        t = port.surface
        self.assertTrue(t.closed)
        self.assertEqual(t.rings, t.panels)
        self.assertEqual(t.n, 11 * t.panels)
        np.testing.assert_array_equal(t.joint[[0, -1]], [[t.panels, 1], [t.panels - 1, t.panels]])
        np.testing.assert_allclose(t.frame(-1, 1), t.frame(0, 0), atol=3e-16)
        self.assertAlmostEqual(t.length @ port.drive, 1)
        with self.assertRaisesRegex(ValueError, "boolean"):
            path.tube(A, closed=1)
        bad = t.joint.copy()
        bad[-1, 1] = -1
        with self.assertRaisesRegex(ValueError, "connectivity"):
            wire.snapshot(replace(t, joint=bad))
        with self.assertRaisesRegex(ValueError, "close"):
            path.line(0.001, 1).tube(A, closed=True)

    def test_reject_corner_and_double_winding(self):
        # The last ring center is at the origin, with a perpendicular tangent.
        corner = TubePath(0 * X, X).line(0.02, 1).arc(R, Y, 1)
        corner.line(0.02, 1).arc(R, -X, 1).line(0.02 - R, 1).arc(R, -Y, 1)
        with self.assertRaisesRegex(ValueError, "tangent"):
            corner.line(0.02 + R, 1).tube(A, closed=True)
        path = TubePath(R * X, Y)
        for tangent in (-X, -Y, X, Y) * 2:
            path.arc(R, tangent, 1)
        with self.assertRaisesRegex(ValueError, "clearance"):
            path.tube(A, closed=True)

    def test_transverse_axes_must_match(self):
        # Two spherical triangles of tangent directions rotate the
        # transverse frame by pi. The last four turns close the route.
        path = TubePath(0 * X, X, Y)
        for tangent in (Y, Z, X, -Y, -Z, X, Y, -X):
            path.arc(R, tangent, 1)
        path.line(4 * R, 1).arc(R, -Y, 1).arc(R, X, 1)
        with self.assertRaisesRegex(ValueError, "frame"):
            path.tube(A, closed=True)

    def test_clearance_at_and_inside_loop(self):
        tube = square().tube(A, closed=True)
        post = TubePath(-0.04 * Z, Z).line(0.08, 2).tube(A)
        # The hole remains free. Check contact at the seam, including
        # the case where only the first or last panel can overlap.
        wire.check_separation(tube, post, 0.026 * Y)
        for x in (-0.003, -0.002, -0.001):
            wire.check_separation(tube, post, x * X + (2 * A + 1e-6) * Y)
            with self.assertRaisesRegex(ValueError, "clearance"):
                wire.check_separation(tube, post, x * X + 2 * A * Y)

    def test_seam_continuity_and_drive(self):
        rng = np.random.default_rng(7782)
        for m in (0, 1, 3):
            port = square().port(A, m=m, closed=True)
            t = port.surface
            p, k = 2 * m + 1, 4.7
            v, d = wire.maps(t, k)
            j = rng.normal(size=t.n) + 1j * rng.normal(size=t.n)
            field = (v @ j).reshape(t.panels, 3 * p + 1)
            left, right, hoop = np.split(field[:, :-1], 3, axis=1)
            charge = (d @ j).reshape(t.panels, p + 1)
            np.testing.assert_array_equal(left, np.roll(right, 1, axis=0))
            np.testing.assert_allclose(t.length @ d[:: p + 1], 0, atol=2e-15)
            derivative = (right - left) / t.length[:, None]
            order = np.arange(1, m + 1) / A
            derivative[:, 1::2] += order * hoop[:, 2::2]
            derivative[:, 2::2] -= order * hoop[:, 1::2]
            np.testing.assert_allclose(derivative, k * charge[:, :p], atol=5e-12)
            body = Currents(t, torch.zeros(3), torch.tensor(j, requires_grad=True))
            np.testing.assert_array_equal(ring_current(body, 0, 0).item(), right[-1, 0])
            u = (1 + np.array([-1, 1]) / np.sqrt(3)) / 2
            sample = ring_current(body, np.arange(t.panels)[:, None], u).mean(dim=1)
            for source in (port, Port(t, np.ones(t.panels) / t.length.sum())):
                total = (sample * torch.tensor(source.drive * t.length)).sum()
                test = torch.tensor(wire.drive(source), dtype=body.j.dtype)
                torch.testing.assert_close(total, test @ body.j)
                (gradient,) = torch.autograd.grad(total.real, body.j, retain_graph=True)
                torch.testing.assert_close(gradient, test)

    def test_move_seam_from_line_to_bend(self):
        a, b = [square(cut=cut).port(A, m=1, closed=True) for cut in (0, 2)]
        n = a.surface.panels
        # Ring i is the outgoing ring of panel i. Rotate the three blocks
        # of rings, panel harmonics and quadratic corrections together.
        index = np.roll(np.arange(n), -2)
        modes = np.arange(3 * n).reshape(n, 3)[index].ravel()
        permute = np.r_[modes, 3 * n + modes, 6 * n + index]
        np.testing.assert_array_equal(wire.drive(b), wire.drive(a)[permute])
        original = curved.matrix(a.surface, 40.0, order=6)
        moved = curved.matrix(b.surface, 40.0, order=6)
        np.testing.assert_allclose(original, original.T, rtol=0, atol=2e-12)
        np.testing.assert_allclose(moved, original[np.ix_(permute, permute)], rtol=1e-10, atol=1e-9)

    def test_pec_residual_across_seam(self):
        def solve(split):
            port = racetrack(R, split=split)
            return DefaultSolver().solve_surfaces(port, frequency_hz=1.5e9, order=6)

        regular, split = solve(False), solve(True)
        a = regular.pec_residual([1, 2], angles=2)
        b = split.pec_residual([9, 0], angles=2)
        self.assertGreater(b.seam_v_m, 0)
        self.assertAlmostEqual(b.seam_v_m / a.seam_v_m, 1, places=8)
        self.assertAlmostEqual(b.total_v_m / a.total_v_m, 1, places=8)
        for ids in ([0, 9], [9, 1], [8, 9], [0, 1], [3, 4]):
            with self.assertRaises(ValueError):
                split.pec_residual(ids)
        # Keep the air test for a returning wire closer than 0.02 radii.
        tube = racetrack(1.005 * A, split=True).surface
        body = Currents(tube, torch.zeros(3), torch.zeros(tube.n, dtype=torch.complex128))
        with self.assertRaisesRegex(ValueError, "insufficient air"):
            _resolution._air((body,), 0, (9, 0))


class LoopFields(TestCase):
    def test_uniform_torus(self):
        k = 80.0
        path = TubePath(R * X, Y)
        for tangent in (-X, -Y, X, Y):
            path.arc(R, tangent, 1)
        tube = path.tube(A, m=0, closed=True)
        source = Port(tube, np.full(4, 1 / (2 * np.pi * R)))
        tx = DefaultSolver().solve_surfaces(source, frequency_hz=k / K_PER_HZ, order=10)
        # Rotational symmetry forces the m=0 solution to be constant.
        # Compare both impedance components with a separate integration.
        actual, expected = tx.impedance.item(), torus_impedance(k)
        self.assertAlmostEqual(actual.real / expected.real, 1, places=8)
        self.assertAlmostEqual(actual.imag / expected.imag, 1, places=8)
        samples = ring_current(tx.currents[0], np.arange(4), 0.5)
        torch.testing.assert_close(
            samples / tx.current, torch.ones_like(samples), atol=2e-9, rtol=0
        )
        # H at the center is the average of fields from circular filaments.
        phi = 2 * np.pi * np.arange(64) / 64
        rho = R + A * np.cos(phi)
        d = np.hypot(rho, A * np.sin(phi))
        field = np.mean(rho**2 * (1 + 1j * k * d) * np.exp(-1j * k * d) / (2 * d**3))
        e, h = tx.near_field([[0, 0, 0]])
        np.testing.assert_allclose(e.numpy(), 0, atol=1e-8)
        np.testing.assert_allclose((h[0] / tx.current).numpy(), field * Z, atol=2e-9)

    def test_loop_refinement(self):
        def impedance(refine, *, m=1, order=6):
            port = square(refine=refine).port(A, m=m, closed=True)
            tx = DefaultSolver().solve_surfaces(port, frequency_hz=1.5e9, order=order)
            return torch.view_as_real(tx.impedance).numpy()

        coarse, mid, fine = (impedance(r) for r in (1, 2, 4))
        # Resolve the resistance and reactance separately. Keep the
        # feed interval fixed and double the cuts on every section.
        self.assertTrue((abs(fine - mid) < abs(mid - coarse)).all())
        np.testing.assert_allclose(fine, mid, rtol=0.002)
        np.testing.assert_allclose(impedance(2, order=8), mid, rtol=5e-8)
        np.testing.assert_allclose(impedance(2, m=2), mid, rtol=5e-5)

    def test_copper_power_reciprocity_and_scattering(self):
        port = square().port(A, m=1, closed=True)
        system = DefaultSolver().prepare_surfaces(port, frequency_hz=1.5e9, conductivity=58e6, order=6)
        tx = system.solve()
        self.assertGreater(tx.conductor_losses[0], 0)
        torch.testing.assert_close(
            tx.accepted_power, tx.radiated_power(order=9) + tx.dissipated_power(), atol=0, rtol=1e-9
        )
        direction = np.array([2, -1, 2]) / 3
        polarization = np.array([1 + 1j, 2, -1j])
        rx = system.solve(voltage=0, incident=(direction, polarization))
        far = tx.far_field(direction[None])[0].numpy()
        scale = -1j * tx.k * ETA / (4 * np.pi)
        np.testing.assert_allclose(polarization @ far, scale * rx.current.item(), rtol=1e-10)
        # Reconstruct intercepted power from the forward scattered field.
        forward = rx.far_field(-direction[None])[0].numpy()
        extinction = (np.vdot(polarization, forward) / scale).real / 2
        self.assertGreater(extinction, 0)
        total = rx.radiated_power(order=9) + rx.dissipated_power()
        self.assertLess(abs(total.item() / extinction - 1), 1e-9)
