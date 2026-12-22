"""Source work on a continuous metal span and on two physical end disks."""

from dataclasses import replace
from math import pi
import unittest

import numpy as np
import torch

from antsolve.solvers.axial import _feed, _meridian
from antsolve.solvers.axial._types import Section
from antsolve.solvers.joint.types import ETA, K_PER_HZ


K = 285e6 * K_PER_HZ
GAP = Section(length=0.5, radius=0.001, span=0.002, source_radius=0.0005)


def stations(section):
    r, z, p, _, _ = _meridian.grid(section, K, 1)
    return r, z, torch.from_numpy(_feed.source(section, K, r, z, p))


class SourceWork(unittest.TestCase):
    def test_volume_source_uses_interior_station_and_half_gap(self):
        for b in (0.00025, 0.0005, GAP.radius):
            section = replace(GAP, source_radius=b)
            r, z, rhs = stations(section)
            inside = np.searchsorted(r, b)
            self.assertEqual(rhs.dtype, torch.complex128)
            self.assertEqual(rhs.shape, (len(r), len(z)))
            self.assertEqual(torch.where(rhs.any(dim=1))[0].tolist(), [inside])
            self.assertFalse(torch.any(rhs[:, z > GAP.span / 2]))
            for d in range(4):
                power = torch.from_numpy((2 * z / GAP.span) ** d)
                exact = GAP.span / (b * b * (d + 1))
                self.assertAlmostEqual((rhs[inside] * power).sum().item() / exact, 1.0, places=13)

    def test_span_uses_both_sides_and_no_conjugate(self):
        section = replace(GAP, source_radius=None)
        r, z, rhs = stations(section)
        inside = np.searchsorted(r, GAP.radius)
        field = torch.full_like(rhs, 2 + 3j)
        current = 0.01 - 0.003j
        field[inside + 1] += current * torch.from_numpy(4 * (2 * z / GAP.span) ** 3)
        q, i = _feed.normalize(section, K, field, rhs)
        self.assertIs(q, field)
        self.assertAlmostEqual(i.item(), current, places=13)
        self.assertTrue(torch.equal(rhs[inside], -rhs[inside + 1]))
        self.assertEqual(torch.where(rhs.any(dim=1))[0].tolist(), [inside, inside + 1])
        self.assertAlmostEqual(rhs[inside + 1].sum().item(), 1j * pi * K / ETA, places=14)

    def test_direct_source_work_and_complex_material_chain(self):
        # Prescribe an exact E_z(r,z) integrated through the disk using
        # Ampere's law Q(b,z) = 1 + j k pi b² E_z(z)/eta for the raw ampere.
        b = GAP.source_radius
        r, z, rhs = stations(GAP)
        trace = np.searchsorted(r, b)
        support = torch.from_numpy((r[:, None] == b) & (z <= GAP.span / 2))
        profile = torch.from_numpy(3 * (2 * z / GAP.span) ** 2)
        admittance = 1 / (72 + 3j)

        def response(x):
            e = -torch.complex(x[0], x[1]) * profile / GAP.span
            raw = (1 + 1j * K * pi * b * b / ETA * e) * support
            q, i = _feed.normalize(GAP, K, raw, rhs)
            return torch.view_as_real(i), q[trace, 0]

        x = torch.tensor([72.0, 3.0], dtype=torch.float64, requires_grad=True)
        value, midpoint = response(x)
        self.assertAlmostEqual(complex(*value.detach().tolist()), admittance, places=13)
        self.assertAlmostEqual(midpoint.item(), admittance, places=13)
        expected = -(admittance**2)
        reverse = torch.autograd.grad(value[0], x)[0]
        torch.testing.assert_close(
            reverse, x.new_tensor([expected.real, -expected.imag]), rtol=1e-9, atol=1e-14
        )
        (_, _), (slope, _) = torch.func.jvp(response, (x,), (x.new_tensor([0.3, -0.7]),))
        self.assertAlmostEqual(
            complex(*slope.detach().tolist()), expected * (0.3 - 0.7j), places=13
        )
        with self.assertRaisesRegex(ArithmeticError, "gap voltage"):
            _feed.normalize(GAP, K, torch.ones_like(rhs), rhs)

    def test_missing_stations(self):
        r, z, p, _, _ = _meridian.grid(GAP, K, 1)
        for bad in [
            replace(GAP, source_radius=0.0),
            replace(GAP, source_radius=0.002),
            replace(GAP, source_radius=0.000499),
        ]:
            with self.assertRaisesRegex(ValueError, "source radius"):
                _feed.source(bad, K, r, z, p)
        with self.assertRaisesRegex(ValueError, "half span"):
            _feed.source(GAP, K, r, z[z != GAP.span / 2], p)
        with self.assertRaisesRegex(ValueError, "both traces"):
            _feed.source(replace(GAP, source_radius=None), K, np.unique(r), z, p)
        with self.assertRaisesRegex(ValueError, "source radius"):
            _feed.source(replace(GAP, source_radius=1e-170), K, np.insert(r, 1, 1e-170), z, p)
        with self.assertRaisesRegex(ValueError, "frequency"):
            _feed.source(GAP, 1e-320, r, z, p)

    def test_reactive_work_recovered_from_a_larger_test_disk(self):
        # Separate integration of the confined-current work in
        # experiments/field/gap/method.md, near the series limit.
        self.assertAlmostEqual(_feed._recovered(1.9, 2.0, 0.55, 1.0, 0j), 128.08722054j, places=7)

    def test_loaded_rods_and_independent_rim_voltage(self):
        collar = replace(GAP, inner=0.00105, outer=0.0015, end=0.002)
        epsilon = torch.tensor(2 - 0.1j, dtype=torch.complex128)
        f = _meridian.solve(collar, K, epsilon, 1, 2 << 30)
        # Direct cylinder work and boundary integral control, 1 V peak.
        self.assertLess(abs(1 / f.current.item() - (72.462700 + 2.051815j)), 0.01)
        self.assertLess(abs(f.heat.item() / 1.151939e-6 - 1), 0.001)
        # Corrupt only the aperture field. Work integrated at the actual
        # source is unchanged, so this must fail the wider-disk check.
        raw = f.q / f.current
        raw[f.r == GAP.radius] += 1e-5j
        rhs = torch.from_numpy(_feed.source(collar, K, f.r, f.z, f.degree))
        with self.assertRaisesRegex(ArithmeticError, "test disk"):
            _feed.normalize(collar, K, raw, rhs, r=f.r)
