"""Per-solid real work and interference in assemblies."""

import unittest

import torch

from necneo.solvers.joint import power
from necneo.solvers.joint.types import Currents
from .fixtures import tetrahedron, tile


class Prescribed(unittest.TestCase):
    def setUp(self):
        shift = torch.tensor([0.0, 0.0, 1.5], dtype=torch.float64)
        j = torch.arange(1, 7, dtype=torch.float64).to(torch.complex128)
        self.metal = Currents(tile(), torch.zeros_like(shift), j[:1])
        self.a = Currents(tetrahedron(), shift, 1j * j, j)
        self.b = Currents(tetrahedron(), -shift, j, -1j * j)
        self.e_h = torch.cat((1j * j, j))

    def test_no_dielectric_and_legacy_one_dielectric(self):
        empty = power.absorbed_powers((self.metal,), 1.0)
        self.assertEqual(empty.shape, (0,))
        self.assertEqual(empty.dtype, torch.float64)
        self.assertEqual(empty.device.type, "cpu")
        self.assertEqual(power.absorbed((self.metal,), 1.0).item(), 0.0)
        currents = self.metal, self.a
        single = power.absorbed(currents, 1.0, order=4, incident=self.e_h)
        vector = power.absorbed_powers(currents, 1.0, order=4, incident=(self.e_h,))
        torch.testing.assert_close(vector, single.reshape(1))

    def test_local_extinction_and_signed_sum(self):
        bodies = self.a, self.b
        incident = self.e_h, 2j * self.e_h
        # uB = -j uA, ||uA||² / 2 = 91. Both J and M do real work.
        expected = torch.tensor([91.0, -182.0], dtype=torch.float64)
        expected -= torch.stack([power.radiated((b,), 1.0, order=6) for b in bodies])
        for solids, illumination, target in (
            (bodies, incident, expected),
            (bodies[::-1], incident[::-1], expected.flip(0)),
        ):
            currents = (self.metal, *solids)
            kwargs = dict(order=6, incident=illumination)
            watts = power.absorbed_powers(currents, 1.0, **kwargs)
            torch.testing.assert_close(watts, target)
            torch.testing.assert_close(power.absorbed(currents, 1.0, **kwargs), watts.sum())

    def test_reject_ambiguous_or_malformed_incident_vectors(self):
        for bad in ((), (self.e_h,), self.e_h, (self.e_h, self.e_h, self.e_h)):
            with self.assertRaisesRegex(ValueError, "incident"):
                power.absorbed_powers((self.a, self.b), 1.0, incident=bad)
        for bad in (None, self.e_h.real, self.e_h[:, None], self.e_h * float("nan")):
            with self.assertRaisesRegex(ValueError, "incident"):
                power.absorbed_powers((self.a,), 1.0, incident=(bad,))
        with self.assertRaisesRegex(ValueError, "metal"):
            power.absorbed_powers((self.a, self.metal), 1.0, incident=(self.e_h,))
