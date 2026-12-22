"""Independent numerical checks for the fixed-ring research diagnostic."""

import unittest

import numpy as np
import torch

from compatibility.validation.mesh.thin_wire import STATIONS, control, dyadic, observations, ring
from antsolve.kernels import NEC2, Geometry, Plan


class ThinWireTests(unittest.TestCase):
    def test_end_terms_for_an_isolated_filament(self):
        # For sin(ks) and cos(ks), I(G'' + k²G) = (IG' - I'G)'.
        # For a constant current the transverse component is also an end term.
        h, wavelength, k = 0.05, 2.4, NEC2.two_pi
        g = Geometry(
            *(
                torch.tensor(v, dtype=torch.float64)
                for v in ([[0, 0, 0]], [[0, 0, 1]], [2 * h], [0.001], wavelength)
            )
        )
        points = np.array([[0.001, 0, 0.011], [0.05, 0, -0.1]])
        rho, _, z = points.T

        def primitive(s):
            r = np.hypot(rho, s - z)
            green = np.exp(-1j * k * r) / r
            derivative = -(1 + 1j * k * r) * green / r**2
            sine, cosine = np.sin(k * s), np.cos(k * s)
            return (
                1j
                * NEC2.field_scale
                / wavelength
                * np.array(
                    [
                        rho * derivative,
                        k * cosine * green - sine * (s - z) * derivative,
                        -k * sine * green - cosine * (s - z) * derivative,
                    ]
                )
            )

        ends = primitive(h) - primitive(-h)
        for i, component in enumerate((0, 2, 2)):
            abc = torch.eye(3, dtype=torch.complex128)[:, i : i + 1]
            e = dyadic(g, abc, points, 32)
            np.testing.assert_allclose(e[:, 0, component], ends[i], rtol=1e-10, atol=1e-9)

    def test_fixed_source_free_rings(self):
        for name, stations in STATIONS.items():
            for tag, position in stations:
                original = ring(control(name, 1), tag, position)[0]
                for factor in (1, 2, 4, 8):
                    with self.subTest(name=name, tag=tag, factor=factor):
                        plan = Plan(control(name, factor))
                        points, normal, tangent, around = ring(plan.m, tag, position)
                        np.testing.assert_array_equal(points, original)
                        np.testing.assert_allclose(np.linalg.norm(around, axis=-1), 1)
                        np.testing.assert_allclose(around @ tangent, 0)
                        g = plan.geometry()
                        relative = points - g.center.numpy()[:, None, :] * g.wavelength.item()
                        axial = relative @ tangent
                        inside = abs(axial[:, 0]) < g.length.numpy() * g.wavelength.item() / 2
                        (idx,) = np.flatnonzero(inside & (plan.tags == tag))
                        self.assertNotIn(idx, plan.feeds)
                        radial = relative[idx] - axial[idx, :, None] * tangent
                        np.testing.assert_allclose(radial, normal * 0.001, atol=1e-14)

    def test_other_wire_accounts_for_circumferential_field(self):
        for row in observations("parallel_lines", 1):
            self.assertAlmostEqual(row["own_circumf_V_m"], 0, places=8)
            self.assertAlmostEqual(row["own_axial_variation_V_m"], 0, places=8)
            self.assertAlmostEqual(row["others_circumf_V_m"], row["circumf_V_m"], places=8)
            self.assertAlmostEqual(
                row["axial_V_m"] ** 2,
                row["axial_mean_V_m"] ** 2 + row["axial_variation_V_m"] ** 2,
            )
