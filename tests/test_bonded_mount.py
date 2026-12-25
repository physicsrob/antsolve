"""Geometry and seam checks for the welded installed beam."""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import torch

from antsolve.solvers.joint.clearance import check_surface
from antsolve.solvers.joint.types import Currents
from examples import installed_beam
from examples.bonded_mount import beam, measure


class BondedMount(unittest.TestCase):
    def test_geometry_and_seams(self):
        axes = np.array(((-1, 0, 0), (1, 0, 0), (0, 0, -1)))
        for x, around, axial in ((-70, 8, 1), (70, 12, 2)):
            with self.subTest(x=x, around=around, axial=axial):
                port, passive, mount = beam(x, around=around, axial=axial)
                surface = mount.surface
                self.assertEqual(len(passive), 3)
                self.assertIs(passive[-1], surface)
                self.assertFalse(mount.ports)
                for rod in (port.surface, *passive[:2]):
                    check_surface(rod, surface, (0, 0, 0))

                center = np.array((x / 1000, 0.040, 0))
                tips = np.array(((-0.210, 0.040, 0), (0.210, 0.040, 0),
                                 (center[0], 0.040, -0.800)))
                seams = []
                for i, (arm, axis, tip) in enumerate(zip(mount.arms, axes, tips, strict=True)):
                    points = surface.xyz[arm].reshape(-1, around, 2, 3, 3)
                    relative = points - center
                    radial = relative - (relative @ axis)[..., None] * axis
                    np.testing.assert_allclose(np.linalg.norm(radial, axis=-1), 0.006)
                    rim = points[-1, :, 1, 2]
                    np.testing.assert_allclose(rim.mean(axis=0), tip, atol=1e-15)
                    if i == 2:
                        np.testing.assert_allclose(points[10 * axial, :, 0, 0, 2], -0.300)
                    seams.extend(surface.mapping[arm][:2 * around:2, 2])

                self.assertEqual(np.count_nonzero(surface.mapping == 0), 3 * around)
                self.assertTrue(all(seams))
                self.assertEqual(len(set(map(abs, seams))), 3 * around // 2)
                np.testing.assert_array_equal(np.sort(seams), np.sort(-np.array(seams)))

                values = np.random.default_rng(9).normal(size=(2, surface.n))
                body = Currents(surface, torch.zeros(3), torch.tensor(values[0] + 1j * values[1]))
                currents = [mount.current(body, arm)[0].item() for arm in range(3)]
                self.assertGreater(max(map(abs, currents)), 0)
                self.assertLess(abs(sum(currents)), 1e-13)

    def test_rods_match_separated_control(self):
        for level, m in ((2, 1), (1, 2)):
            with self.subTest(level=level, m=m):
                settings = dict(lengths_mm=(380, 325, 295), level=level, m=m)
                control, separated = installed_beam.beam(**settings)
                port, passive, _ = beam(70, **settings)
                for rod, reference in zip((port.surface, *passive[:2]),
                                          (control.surface, *separated), strict=True):
                    np.testing.assert_array_equal(rod.origin, reference.origin)
                    np.testing.assert_array_equal(rod.length, reference.length)
                    self.assertEqual(rod.m, reference.m)

    def test_measure_reports_mast_current_toward_positive_z(self):
        settings = dict(lengths_mm=(380, 325, 295), level=2, m=2, axial=2)
        port, passive, mount = beam(70, **settings)
        surface = mount.surface
        values = np.random.default_rng(9).normal(size=(2, surface.n))
        body = Currents(surface, torch.zeros(3), torch.tensor(values[0] + 1j * values[1]))
        downward = mount.current(body, 2)[20].item()
        self.assertGreater(abs(downward), 0)
        with (
            patch("examples.bonded_mount.beam", return_value=(port, passive, mount)) as build,
            patch("examples.bonded_mount.installed_beam.solve",
                  return_value=SimpleNamespace(currents=(body,))),
            patch("examples.bonded_mount.installed_beam.summarize", return_value={}) as summary,
        ):
            result = measure(70, **settings)
        build.assert_called_once_with(70, around=8, **settings)
        self.assertEqual(summary.call_args.kwargs["mast_current"], -downward)
        for arm, current in enumerate(result["seam_currents_a"]):
            self.assertEqual(current, mount.current(body, arm)[0].item())

    def test_unsupported_contact(self):
        with self.assertRaisesRegex(ValueError, "supported welded mast positions"):
            beam(0)

    def test_tangent_rod_rejected(self):
        rod = SimpleNamespace(origin=np.array([[0.070, 0, -0.1]]), a=0.034)
        port, passive = installed_beam.beam()
        with patch("examples.bonded_mount.installed_beam.beam", return_value=(port, (rod, passive[1]))):
            with self.assertRaisesRegex(ValueError, "positive gap to the rods"):
                beam(70)
