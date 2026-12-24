"""Offline numerical controls. No native executable or diagnostic files required."""

from dataclasses import FrozenInstanceError, replace
import unittest

import numpy as np
import torch

from antsolve import Model, Wire, parse_program
from tests.fixtures import model
from antsolve.kernels import Geometry, NEC2, Plan, charge, fields


def dipole(n=21):
    wire = Wire(1, n, (0, 0, -0.25), (0, 0, 0.25), 0.001)
    return Model((wire,), ((1, (n + 1) // 2, 1.0),), 299.792458)


def host(g):
    return Geometry(*[v.numpy() for v in (g.center, g.direction, g.length, g.radius, g.wavelength)])


class WireTests(unittest.TestCase):
    def test_profile_units_precision_and_batch(self):
        model = dipole(11)
        p = Plan(model)
        self.assertIs(p.profile, NEC2)
        with self.assertRaises(FrozenInstanceError):
            p.profile.eta = 377.0
        self.assertEqual(p.geometry().wavelength.item(), 299.8 / model.f)
        g = p.geometry(frequency=[149.9e6, 299.8e6])
        self.assertEqual(g.center.dtype, torch.float64)
        torch.testing.assert_close(g.wavelength, p.alg.arr([2, 1]))
        m, b, x, abc = p.solve(g, tile=4)
        self.assertEqual(m.shape, (2, 11, 11))
        self.assertEqual(m.dtype, torch.complex128)
        torch.testing.assert_close(m @ x[..., None], b[..., None], rtol=1e-10, atol=1e-10)
        torch.testing.assert_close(b[:, 5], p.alg.arr([-22, -22], "complex128"))
        for i, frequency in enumerate([149.9, 299.8]):
            other = Plan(replace(model, f=frequency)).solve(tile=None)
            torch.testing.assert_close(m[i], other[0])
            torch.testing.assert_close(abc[0][i] + abc[2][i], other[3][0] + other[3][2])

    def test_public_feeds_from_pinned_traces(self):
        # Raw native ports are recorded even when the original trace directories
        # are unavailable. Use public wire fixtures with identical input values.
        # Complex ohms from the 1981 double-precision traces, before formatting.
        ports = {
            "half": complex(84.81629538675018, 48.00862023879308),
            "horizontal_g0": complex(41.96184515467686, -12.74807734521936),
            "horizontal_g1": complex(18.72367164109514, -12.762197008462273),
            "inverted_v": complex(13.564515939076843, -229.28474729373679),
            "loaded": complex(96.81629538674909, 57.426878074875106),
            "parallel_lines": complex(0.2366084078255039, 7.319625145400014),
            "short": complex(1.3306473675367938, -2006.8552440782657),
            "thick_ek": complex(113.51804117587513, 30.75778121602685),
            "yagi": complex(30.43217911172641, 48.63224654202379),
        }
        for name, reference in ports.items():
            with self.subTest(name=name):
                job = parse_program(model(name).read_bytes())
                p = Plan(job.executions[0].model)
                _, _, _, (a, b, c) = p.solve()
                (feed,) = p.feeds
                z = (p.voltage[feed] / (a + c)[feed]).item()
                self.assertLess(abs(z - reference), 1e-6)

    def test_drive_linearity_and_charge(self):
        p = Plan(dipole())
        g = p.geometry()
        drives = torch.stack((p.voltage, p.voltage * (2 + 1j)))
        _, _, _, abc = p.solve(g, voltage=drives)
        for component in abc:
            torch.testing.assert_close(component[1], component[0] * (2 + 1j))
        density = charge(g, abc, p.m.f * 1e6)
        torch.testing.assert_close(density * p.m.f * 1e6 * g.wavelength, 1j * abc[1])
        # INTX takes directional adaptive steps. Check antisymmetry in norm,
        # including the almost-zero center segment.
        asymmetry = torch.linalg.vector_norm(density + density.flip(-1))
        self.assertLess(asymmetry / torch.linalg.vector_norm(density), 1e-6)

    def test_charge_uses_the_segment_axis_and_near_fields_require_one_solution(self):
        p = Plan(dipole(11))
        frequencies = [200e6, 250e6, 300e6]
        g = p.geometry(frequency_hz=frequencies)
        abc = p.solve(g)[-1]
        density = charge(g, abc, frequencies)
        self.assertEqual(density.shape, (3, 11))
        for i, frequency in enumerate(frequencies):
            one = p.geometry(frequency_hz=frequency)
            single = p.solve(one)[-1]
            expected = charge(one, single, frequency)
            torch.testing.assert_close(density[i], expected)
            np.testing.assert_allclose(
                charge(host(one), tuple(v.numpy() for v in single), frequency), expected.numpy()
            )
        for geometry, currents in ((g, abc), (one, abc), (g, single)):
            with self.assertRaisesRegex(ValueError, "unbatched"):
                fields(geometry, currents, [[0.31, 0.24, 0.2]], plan=p)

    def test_lumped_cutoff_includes_equality(self):
        model = replace(dipole(3), f=299.8)
        p = Plan(model)
        g = p.geometry()
        r = torch.sqrt((g.center[1, 2] - g.center[0, 2]) ** 2 + g.radius[0] ** 2).item()
        cutoff = Plan(model, kh=r).interactions(g, slice(None))
        full = Plan(model, kh=r * 1.01).interactions(g, slice(None))
        self.assertEqual(cutoff[1][1, 0], 0j)
        self.assertGreater(abs(full[1][1, 0]), 1.0)

    def test_broadside_field_sign_and_scaling(self):
        p = Plan(dipole(1))
        g = p.geometry()
        abc = p.alg.arr([[1], [0], [0]], "complex128")
        et, ep = p.field(g, abc, [np.pi / 2], [0])
        expected = 1j * NEC2.radiation_scale * NEC2.two_pi * g.length
        torch.testing.assert_close(et, expected)
        self.assertEqual(ep.item(), 0j)

    def test_load_placement_and_sum(self):
        p = Plan(
            replace(
                dipole(11),
                f=149.9,
                loads=(
                    (0, 1, 6, 6, 5.0, 3e-9, 5.3e-11),
                    (4, 0, 5, 6, 7.0, -6.0, 0.0),
                ),
            )
        )
        g = p.geometry()
        result = p.model_loads(g)
        expected = torch.zeros_like(result)
        jw = 1j * NEC2.load_scale / 2
        expected[5] = 5 + jw * 3e-9 + 1 / (jw * 5.3e-11)
        expected[4:6] += 7 - 6j
        torch.testing.assert_close(result, expected)
        np.testing.assert_allclose(p.model_loads(host(g)), expected.numpy())

    def test_native_impedances_per_normalized_length(self):
        # Unit 98 from the recovered trace build. 11 segments on a 0.5 m
        # dipole at 149.9 MHz. Last three cases span the ZINT branches.
        controls = [
            (0, 5.0, 3e-9, 5.3e-11, 220 - 757.1210458032408j),
            (1, 5.0, 3e-9, 5.3e-11, 66.45857708636758 + 101.01556558598386j),
            (2, 5.0, 3e-9, 5.3e-11, 10 - 19386.142793466297j),
            (3, 5.0, 3e-9, 5.3e-11, 2.4215737075383856 + 4.283890504476352j),
            (4, 7.0, 6.0, 0.0, 308 + 264j),
            (5, 1e4, 0.0, 0.0, 93.62700223665225 + 73.04361207174654j),
            (5, 1e6, 0.0, 0.0, 7.9075714107658746 + 7.743410497522415j),
            (5, 1e8, 0.0, 0.0, 0.7745966679416857 + 0.7745966679416857j),
        ]
        for kind, r, inductance, cap, ref in controls:
            with self.subTest(kind=kind, resistance_or_conductivity=r):
                card = (kind, 1, 6, 6, r, inductance, cap)
                p = Plan(replace(dipole(11), f=149.9, loads=(card,)))
                g = p.geometry()
                z = (p.model_loads(g) / g.length)[5].item()
                self.assertLess(abs(z - ref) / abs(ref), 1e-11)

    def test_near_field_projection(self):
        # Printed NEC-2 NE and NH controls. The last point is beyond KH.
        p = Plan(replace(dipole(11), f=149.9))
        g = p.geometry()
        abc = tuple(v.numpy() for v in p.solve(g)[-1])
        points = [[0.02, 0.01, 0.15], [1.12, 0.01, 0.15], [2.22, 0.01, 0.15]]
        e, h = fields(host(g), abc, points)
        for field, comp, magnitude, phase in [
            (e, 2, [9.1504e-2, 3.8487e-2, 2.0537e-2], [-47.07, 137.89, -51.01]),
            (h, 1, [5.2928e-3, 1.1152e-4, 5.5815e-5], [87.79, -41.75, 129.04]),
        ]:
            values = field[:, comp]
            np.testing.assert_allclose(abs(values), magnitude, rtol=5e-5)
            np.testing.assert_allclose(np.angle(values, deg=True), phase, atol=0.005, rtol=0)
        # Both native listings give a purely axial field at the feed.
        electric, magnetic = fields(host(g), abc, [[0, 0, 0]])
        np.testing.assert_allclose(electric, [[0, 0, -22]], atol=1e-4)
        np.testing.assert_array_equal(magnetic, np.zeros((1, 3)))
        with self.assertRaisesRegex(ValueError, "finite Cartesian"):
            fields(host(g), abc, [[0, 0, np.nan]])

    def test_unsupported_paths(self):
        with self.assertRaisesRegex(ValueError, "ground"):
            Plan(replace(dipole(), ground=2))
        p = Plan(dipole())
        with self.assertRaisesRegex(ValueError, "quadrature"):
            p.solve(order="moment")
        with self.assertRaisesRegex(ValueError, "parallel"):
            p = Plan(replace(dipole(), loads=((1, 1, 0, 0, 0, 0, 0),)))
            p.model_loads(p.geometry())
