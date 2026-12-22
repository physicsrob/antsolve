"""Flux accounting on faceted tubing and through finite metal junctions."""

import unittest

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.joint import dipole, junction, metal
from antsolve.solvers.joint.types import ETA, Currents

X, Y, Z = np.eye(3)


def trial(model):
    rng = np.random.default_rng(2401)
    x, y = rng.normal(size=(2, model.surface.n))
    return Currents(model.surface, torch.zeros(3), torch.tensor(x + 1j * y))


def divergence(body):
    labels = body.surface.mapping
    return (np.sign(labels) * np.r_[0, body.j.numpy()][abs(labels)]).sum(axis=1)


class Profile(unittest.TestCase):
    def test_uniform_tube_limit(self):
        base = dipole(-X, X, 0.006, 0.1)
        p = junction.TubeProfile(0.006).line(0.95, 12, graded=True)
        p.line(0.1, 2, drive=True).line(0.95, 12, graded=True)
        actual = p.build(-X, X).ports[0]
        np.testing.assert_array_equal(actual.surface.mapping, base.surface.mapping)
        np.testing.assert_allclose(actual.surface.points, base.surface.points, atol=2e-15)
        np.testing.assert_allclose(metal.drive(actual), metal.drive(base), atol=2e-15)
        self.assertFalse(actual.drive.flags.writeable)

    def test_taper_shoulder_and_cuts(self):
        p = junction.TubeProfile(0.003).line(0.10, 2, radius=0.002).step(0.001, 2)
        p.line(0.04, 3, drive=True).step(0.004).line(0.17, 4, graded=True)
        axis = (2 * X - Y + 2 * Z) / 3
        shape = p.build(Y, axis, around=7)
        s = shape.surface
        rings = s.points.reshape(-1, 7, 3)
        positions = (rings.mean(axis=1) - Y) @ axis
        np.testing.assert_allclose(positions[2:5], 0.10)
        np.testing.assert_allclose(positions[7:9], 0.14)
        radii = np.linalg.norm(rings - rings.mean(axis=1)[:, None], axis=2)
        np.testing.assert_allclose(radii[:5, 0], [0.003, 0.0025, 0.002, np.sqrt(2) * 0.001, 0.001])
        a, b, c = s.xyz.transpose(1, 0, 2)
        areas = (np.cross(b - a, c - a) @ axis).reshape(-1, 14).sum(1) / 2
        factor = 7 * np.sin(2 * np.pi / 7) / 2
        self.assertAlmostEqual(areas[2:4].sum(), factor * (0.002**2 - 0.001**2))
        self.assertAlmostEqual(areas[7], factor * (0.001**2 - 0.004**2))
        body = trial(shape)
        currents = shape.current(body).numpy()
        div = divergence(body).reshape(-1, 7, 2)
        np.testing.assert_allclose(np.diff(currents), div.sum(axis=(1, 2)), atol=1e-13)
        self.assertEqual(currents[0], 0)
        self.assertEqual(currents[-1], 0)
        # A transverse cut at fraction t sees (2t-t²) of each lower
        # triangle and t² of the upper. Integrate across the drive.
        mean = currents[4:7] + div[4:7].sum(axis=1) @ [2 / 3, 1 / 3]
        self.assertAlmostEqual(metal.drive(shape.ports[0]) @ body.j.numpy(), mean.mean())


class Weld(unittest.TestCase):
    def test_three_way_seam(self):
        u = (2 * X - Y + 2 * Z) / 3
        v = (2 * X + 2 * Y - Z) / 3
        directions = (-u, u, 0.5 * u + np.sqrt(0.75) * v)
        arm = junction.TubeProfile(0.003).line(0.009, 2).line(0.015, 2, drive=True)
        shape = junction.welded_tubes(Y, [(d, arm) for d in directions], around=12)
        s = shape.surface
        self.assertEqual(np.count_nonzero(s.mapping == 0), 36)
        self.assertEqual(len(s.points) - (s.n + 36) + len(s.triangles), -1)
        self.assertTrue(all(p.surface is s for p in shape.ports))
        body = trial(shape)
        div = divergence(body)
        total = charge_rate = 0j
        for i, (axis, span) in enumerate(zip(directions, shape.arms, strict=True)):
            verts = s.xyz[span].reshape(-1, 12, 2, 3, 3)[:, :, 0, 0] - Y
            xyz = verts[0]
            distance = xyz @ axis
            # On the first ring every point belongs to this cylinder and
            # at least one more cylinder of the same radius.
            projections = xyz @ np.array(directions).T
            np.testing.assert_allclose(np.sort(projections)[:, -2], distance, atol=1e-15)
            offset = xyz - distance[:, None] * axis
            np.testing.assert_allclose(np.linalg.norm(offset, axis=1), 0.003)
            np.testing.assert_allclose(verts[2] @ axis, 0.009)
            current = shape.current(body, i).numpy()
            np.testing.assert_allclose(
                np.diff(current), div[span].reshape(-1, 24).sum(axis=1), atol=1e-13
            )
            total += current[0]
            charge_rate += current[2] - div[span][:48].sum()
        self.assertLess(abs(total), 1e-13)
        self.assertLess(abs(charge_rate), 1e-13)


class Block(unittest.TestCase):
    def test_four_radials_and_an_unequal_vertical(self):
        vertical = junction.TubeProfile(0.0127).line(0.10, 3, drive=True)
        vertical.line(0.25, 4, radius=0.008, graded=True)
        radial = junction.TubeProfile(0.000512).line(0.2, 3)
        directions = ((2 * X - Y + 2 * Z) / 3, (2 * X + 2 * Y - Z) / 3)
        u, v = directions
        w = np.cross(u, v)
        arms = [(w, vertical)] + [(t, radial) for t in (u, -u, v, -v)]
        for n in (4, 8, 12):
            model = junction.tube_hub(Z, 0.04, arms, around=n, rings=3)
            s = model.surface
            free = np.count_nonzero(s.mapping == 0)
            self.assertEqual(free, 5 * n)
            self.assertEqual(len(s.points) - s.n - free + len(s.triangles), -3)
            self.assertEqual(len(model.ports), 1)
            # Area equals the entire block less the five apertures.
            block = slice(0, model.arms[0].start)
            a, b, c = s.xyz[block].transpose(1, 0, 2)
            area = np.cross(b - a, c - a) / 2
            holes = n * np.sin(2 * np.pi / n) / 2 * (0.0127**2 + 4 * 0.000512**2)
            self.assertAlmostEqual(np.linalg.norm(area, axis=1).sum(), 6 * 0.04**2 - holes)
            self.assertTrue((np.sum((a - Z) * area, axis=1) > 0).all())
            # Match every rotated triangle by its vertex IDs. A single
            # diagonal across the bottom square would favour two radials.
            pts = (s.points - Z) @ np.stack((u, v, w)).T
            rotated = pts[:, [1, 0, 2]] * [-1, 1, 1]
            dist = np.linalg.norm(rotated[:, None] - pts, axis=-1)
            self.assertLess(dist.min(axis=1).max(), 1e-14)
            mapped = dist.argmin(axis=1)[s.triangles]
            self.assertEqual(
                {tuple(sorted(t)) for t in mapped}, {tuple(sorted(t)) for t in s.triangles}
            )
            body = trial(model)
            total = sum(model.current(body, i)[0].item() for i in range(len(arms)))
            self.assertAlmostEqual(total, divergence(body)[block].sum())
            np.testing.assert_allclose(model.ports[0].drive[model.arms[0].start], w / 0.10)

    def test_six_faces_open_into_tubes(self):
        p = junction.TubeProfile(0.001).line(0.04, 2)
        arms = [(t, p) for t in (X, Y, Z, -X, -Y, -Z)]
        shape = junction.tube_hub(0 * Z, 0.01, arms, around=8)
        self.assertFalse(shape.ports)
        self.assertEqual(np.count_nonzero(shape.surface.mapping == 0), 6 * 8)


class Validation(unittest.TestCase):
    def test_invalid_or_unresolved_geometry(self):
        p = junction.TubeProfile(0.001).line(0.01, 1)
        live = torch.tensor(0.002, requires_grad=True)
        for bad in (0, np.inf, 1j, True, live):
            with self.assertRaises(ValueError):
                junction.TubeProfile(bad)
            with self.assertRaises(ValueError):
                p.line(bad, 1)
            with self.assertRaises(ValueError):
                p.step(bad)
        with self.assertRaisesRegex(ValueError, "change"):
            p.step(0.001)
        with self.assertRaises(ValueError):
            p.line(0.08, 3, drive=1)
        with self.assertRaises(ValueError):
            p.line(0.1, 10**15)
        with self.assertRaisesRegex(ValueError, "nonempty"):
            junction.TubeProfile(0.001).build(X, Y)
        with self.assertRaisesRegex(ValueError, "overlap|intersect"):
            junction.TubeProfile(0.001).step(0.003).step(0.002).build(X, Z)
        with self.assertRaises(ValueError):
            p.build(X, (0, 0, live))
        for bad in (0, 2, 3.5, 2**63, False):
            with self.assertRaises(ValueError):
                p.build(X, Y, around=bad)
        shape = p.build(X, Y)
        body = trial(shape)
        for arm in (-1, True, 1, 0.0):
            with self.assertRaises(ValueError):
                shape.current(body, arm)
        with self.assertRaises(ValueError):
            p.build(X, Z).current(body)

    def test_multidrive_storage_checked_before_meshing(self):
        p = junction.TubeProfile(0.002)
        for _ in range(200):
            p.line(0.1, 300, drive=True)
        with self.assertRaisesRegex(ValueError, "port fields"):
            p.build(X, Y)

    def test_forbidden_junctions(self):
        arm = junction.TubeProfile(0.01).line(0.04, 3)
        tee = [(X, arm), (-X, arm), (Z, arm)]
        for p in (
            junction.TubeProfile(0.01).line(0.001, 1),
            junction.TubeProfile(0.01).line(0.025, 2, drive=True),
            junction.TubeProfile(0.01).line(0.03, 2, radius=0.008),
            junction.TubeProfile(0.004).line(0.1, 2),
        ):
            with self.assertRaises(ValueError):
                junction.welded_tubes(X, tee[:2] + [(Z, p)])
        for dirs in ((X, Z), (X, Y, Z), (X, X, Y), (X, Y, X + Y)):
            with self.assertRaises(ValueError):
                junction.welded_tubes(X, [(t, arm) for t in dirs])
        with self.assertRaises(ValueError):
            junction.welded_tubes(Y, tee, around=6)
        for t in (X, X + Z):
            with self.assertRaises(ValueError):
                junction.tube_hub(X, 0.05, tee[:2] + [(t, arm)])
        with self.assertRaises(ValueError):
            junction.tube_hub(X, 0.018, tee)
        with self.assertRaises(ValueError):
            junction.tube_hub(X, 0.04, tee, rings=10**12)


class Exchange(unittest.TestCase):
    def test_tapped_dipole(self):
        lead = junction.TubeProfile(0.002).line(0.008, 1)
        lead.line(0.010, 1, drive=True).line(0.10, 4, graded=True)
        arm = junction.TubeProfile(0.002).line(0.008, 1).step(0.0015)
        arm.line(0.010, 1, drive=True).line(0.10, 4, graded=True)
        tee = junction.welded_tubes(0 * Z, ((Z, lead), (-X, arm), (X, arm)))
        system = DefaultSolver().prepare_surfaces(tee.ports, frequency_hz=600e6, order=10)
        v = torch.eye(3, dtype=torch.complex128)
        states = system.solve_drives(v)
        y = torch.stack([s.current for s in states], dim=1)
        torch.testing.assert_close(y, y.T, rtol=1e-10, atol=1e-13)
        self.assertGreater(torch.linalg.eigvalsh(y.real)[0], 0)
        self.assertGreater(y[0, 1].abs(), 1e-4)
        # Both branches see the same wave and the same mesh after a
        # half-turn about the lead. Reciprocity alone cannot force this.
        torch.testing.assert_close(y[1, 0], y[2, 0], rtol=1e-8, atol=1e-12)
        # Also exchange each feed with a transverse plane wave. This
        # exercises field recovery independently of port work.
        direction = (2 * X - Y + 2 * Z) / 3
        polarization = (2 * X + 2 * Y - Z) / 3
        rx = system.solve(voltage=0, incident=(direction, polarization))
        for i, s in enumerate(states):
            f = s.far_field(direction[None])[0]
            torch.testing.assert_close(
                f @ torch.tensor(polarization, dtype=f.dtype),
                -1j * s.k * ETA / (4 * np.pi) * rx.current[i],
                rtol=1e-9,
                atol=1e-12,
            )
            self.assertLess(abs((s.radiated_power() / s.accepted_power).item() - 1), 2e-8)
            body = s.currents[0]
            div = divergence(body)
            flux = sum(tee.current(body, i)[1].item() for i in range(3))
            rate = sum(div[r][:16].sum() for r in tee.arms)
            self.assertGreater(abs(flux), 1e-8)
            self.assertLess(abs(flux - rate), 1e-16)
