"""Power checks with prescribed currents, independent of the feed and global solve."""

from math import pi
import unittest

import torch

from antsolve.solvers.joint import power
from antsolve.solvers.joint.types import ETA, Currents
from .fixtures import tetrahedron, tile


def _sheet(current, z=0.0):
    shift = torch.as_tensor([0.0, 0.0, z], dtype=torch.float64)
    j = torch.tensor([current], dtype=torch.complex128)
    return Currents(tile(), shift, j)


class Radiation(unittest.TestCase):
    def test_dipole_limit(self):
        # A unit crossing current on this diagonal has moment (-1,1,0)/3 A m.
        k = 1e-4
        value = power.radiated((_sheet(1j),), k, order=3)
        expected = ETA * k**2 * (2 / 9) / (12 * pi)
        self.assertAlmostEqual(float(value / expected), 1.0, places=8)

    def test_size_preserves_local_extent_and_small_relative_shift(self):
        first = _sheet(1)
        second = _sheet(1)
        first.shift[1] = second.shift[1] = 1e20
        second.shift[0] = 1e-9
        expected = ((1 + 1e-9) ** 2 + 1) ** 0.5
        self.assertAlmostEqual(power.electrical_size((first, second), 1.0), expected, places=14)

    def test_widely_spaced_in_phase_sheets(self):
        k = 1e-4
        phase = 2 * pi * 5.25
        first = _sheet(1)
        second = _sheet(1, z=phase / k)
        shift = second.shift.requires_grad_()
        single = power.radiated((first,), k)
        ratio = power.radiated((first, second), k) / (2 * single)
        # Integrate (1 + u²) cos(phase u) for transverse dipoles at sin(phase) = 1.
        expected = 1 + 1.5 * (1 / phase - 1 / phase**3)
        self.assertAlmostEqual(ratio.item(), expected, places=8)
        slope = torch.autograd.grad(ratio, shift)[0][2] / k
        self.assertAlmostEqual(slope.item(), 1.5 * (-2 / phase**2 + 3 / phase**4), places=8)

    def test_interference_and_spacing_derivative(self):
        first = _sheet(1.0)
        second = _sheet(-1.0, z=0.1)
        single = power.radiated((first,), 1.0, order=8)
        combined = power.radiated((first, second), 1.0, order=8)
        self.assertGreater(float(combined), 0)
        self.assertLess(float(combined), 0.01 * float(single))

        def watts(shift):
            moved = Currents(second.surface, shift, second.j)
            return power.radiated((first, moved), 1.0, order=8)

        shift = second.shift.requires_grad_()
        slope = torch.autograd.grad(watts(shift), shift)[0]
        step = torch.tensor([0, 0, 1e-5], dtype=torch.float64)
        delta = (watts(shift.detach() + step) - watts(shift.detach() - step)) / (2 * step[2])
        self.assertGreater(float(delta), 0)
        torch.testing.assert_close(slope[2], delta, rtol=1e-7, atol=1e-12)

    def test_translation_preserves_interference_and_spacing_derivative(self):
        first, second = _sheet(1), _sheet(-1)
        # Both offsets remain exactly representable at the translated origin.
        spacing = torch.tensor(0.125, dtype=torch.float64, requires_grad=True)

        def measure(origin):
            offset = origin.new_tensor([0, 0, 0.5]) * spacing
            left = Currents(first.surface, origin - offset, first.j)
            right = Currents(second.surface, origin + offset, second.j)
            watts = power.radiated((left, right), 1.0)
            return watts, torch.autograd.grad(watts, spacing)[0]

        base = measure(first.shift)
        moved = measure(first.shift.new_full((3,), 2**24))
        self.assertGreater(base[1].item(), 0)
        torch.testing.assert_close(moved, base, rtol=1e-12, atol=1e-14)

    def test_extinction_uses_conjugates_and_keeps_signed_residual(self):
        j = torch.arange(6, dtype=torch.float64).to(torch.complex128)
        body = Currents(tetrahedron(), torch.zeros(3, dtype=torch.float64), 1j * j, -j)
        incident = torch.cat((body.j, body.m))
        k = 0.5
        scattered = power.radiated((body,), k, order=8)
        for sign in (-1, 1):
            absorbed = power.absorbed((body,), k, incident=sign * incident, order=8)
            self.assertAlmostEqual(float(absorbed + scattered), sign * 55)
        self.assertEqual(float(power.absorbed((_sheet(1),), k)), 0)
        with self.assertRaisesRegex(ValueError, "incident"):
            power.absorbed((body,), k)
        with self.assertRaisesRegex(ValueError, "one dielectric"):
            power.absorbed((body, body), k, incident=incident)

    def test_orders(self):
        for order in [True, 1, 1.5, 10**10]:
            with self.assertRaisesRegex(ValueError, "order"):
                power.radiated((_sheet(1),), 1.0, order=order)


class Flux(unittest.TestCase):
    def test_intersection_between_nodes(self):
        # Every vertex lies outside, yet the diagonal crosses both vertical faces.
        sheet = _sheet(1.0, z=0.17)
        with self.assertRaisesRegex(ValueError, "intersect"):
            power.flux((sheet,), 1.0, (0.5, 0.5, 0.17), 0.25, order=2)
        # A closed box within the solid cannot use exterior fields.
        zero = torch.zeros(6, dtype=torch.complex128)
        body = Currents(tetrahedron(), sheet.shift, zero, zero)
        with self.assertRaisesRegex(ValueError, "inside"):
            power.flux((body,), 1.0, (0.2, 0.2, 0.37), 0.01, order=2)

    def test_invalid_box(self):
        sheets = (_sheet(1),)
        for half in (0, -1, float("inf"), 1e-200, 1e200):
            with self.assertRaises(ValueError):
                power.flux(sheets, 1.0, (1, 2, 3), half)
        with self.assertRaises(ValueError):
            power.flux(sheets, 1.0, (0, 0), 0.25)

    def test_lossy_body_inward_flux(self):
        # A prescribed metal current illuminates one homogeneous block. Both
        # source and scattered fields contribute to the flux through the box.
        from antsolve.solvers.joint import coupling, solid

        k = 1.0
        center = (0.5, 0.5, 0.0)
        sheet = _sheet(1 + 2j, z=-1.8)
        cube = solid.cube(center, 0.7, 1)
        offset = -sheet.shift.numpy()
        incident = (
            -torch.from_numpy(coupling.mutual(cube, sheet.surface, k, offset, dielectric=True))
            @ sheet.j
        )
        u = torch.linalg.solve(torch.from_numpy(solid.matrix(cube, k, 2 - 0.2j)), incident)
        body = Currents(cube, torch.zeros(3, dtype=torch.float64), *u.chunk(2))
        combined = sheet, body
        heat = power.absorbed(combined, k, incident=incident)
        self.assertGreater(float(heat), 0.0)
        inward = power.flux(combined, k, center, 0.9, order=14)
        torch.testing.assert_close(inward, heat, rtol=1e-4, atol=1e-12)

        # Removing the source should produce net outward scattered power.
        scattered = power.radiated((body,), k)
        wrong = power.flux((body,), k, center, 0.9, order=14)
        torch.testing.assert_close(wrong, -scattered, rtol=1e-4, atol=1e-12)

    def test_plane_wave_adds_incident_field(self):
        from antsolve.solvers.joint import fields, solid

        wave = ((2 / 3, -1 / 3, 2 / 3), (1 + 2j, 2 + 4j, 0))
        k, center = 1.0, (0.25, -0.5, 0.25)
        cube = solid.cube(center, 0.7, 1)
        shift = torch.zeros(3, dtype=torch.float64)
        rhs = fields.incident(cube, k, shift, *wave, dielectric=True)
        u = torch.linalg.solve(torch.from_numpy(solid.matrix(cube, k, 2 - 0.2j)), rhs)
        currents = (Currents(cube, shift, *u.chunk(2)),)
        heat = power.absorbed(currents, k, incident=rhs)
        self.assertGreater(float(heat), 0.0)
        inward = power.flux(currents, k, center, 0.9, plane_wave=wave, order=14)
        torch.testing.assert_close(inward, heat, rtol=1e-4, atol=1e-12)

    def test_lossless_residual_is_interior_leakage(self):
        # Exact interior equivalent currents radiate nothing outside the solid.
        # On an approximate mesh, the residual absorption equals their leaked
        # radiation in the fictitious infinite interior medium. Its impedance
        # is ETA/s, so the magnetic coefficient is s*M/ETA and watts scale by 1/s.
        from antsolve.solvers.joint import coupling, solid

        sheet = _sheet(1 + 2j, z=-1.8)
        ratio = 2.0**0.5
        errors = []
        for divisions in (1, 2):
            cube = solid.cube((0.5, 0.5, 0.0), 0.7, divisions)
            block = coupling.mutual(cube, sheet.surface, 1.0, -sheet.shift.numpy(), dielectric=True)
            incident = -torch.from_numpy(block) @ sheet.j
            solved = torch.linalg.solve(torch.from_numpy(solid.matrix(cube, 1.0, 2.0)), incident)
            j, m = solved.chunk(2)
            body = Currents(cube, torch.zeros(3, dtype=torch.float64), j, m)
            residual = power.absorbed((sheet, body), 1.0, incident=incident)
            interior = Currents(cube, body.shift, j, m * ratio)
            leaked = power.radiated((interior,), ratio) / ratio
            torch.testing.assert_close(residual, leaked, rtol=1e-5, atol=1e-10)
            errors.append(float(residual))
        self.assertGreater(errors[0], 1e-6)
        self.assertLess(errors[1], errors[0])
