"""Physical port and radiation checks for a coax-fed monopole.

The reference CSV paths below refer to revision 273dcf1.
"""

from dataclasses import replace
from math import cos, log, pi, sin, sqrt
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver, NEC2
from antsolve.solvers import diagnostics as checks
from antsolve.solvers._conventions import ETA, K_PER_HZ
from antsolve.solvers.axial import CoaxialFeed, Jacket, _coax, _meridian, _radiation
from antsolve.solvers.axial._types import Field, Section


VACUUM = dict(
    height=0.03125,
    radius=0.00117,
    frequency_hz=2.133e9,
    feed=CoaxialFeed(pin_radius=0.00117, wall_radius=0.0022),
)


class Monopole(unittest.TestCase):
    def test_vacuum_against_independent_integral_equation(self):
        # experiments/lab/coax/independent.csv, vacuum, n=24. Convert
        # equivalent dipole mS to physical monopole mS.
        result = DefaultSolver().solve_monopole(**VACUUM)
        reference = 2 * (14.41415942 + 2.23199619j)
        self.assertLess(abs(1000 / result.impedance.item() - reference), 0.002)
        self.assertLess(abs(result.radiated_power() / result.accepted_power - 1), 1e-3)
        directions = [[1, 0, 0], [0.8, 0, -0.6], [0.8, 0, 0.6]]
        far = result.far_field(directions)
        self.assertEqual(far[1].norm().item(), 0)
        self.assertGreater(far[0].norm().item(), far[2].norm().item())
        self.assertGreater(far[2].norm().item(), 0)
        z0 = ETA * log(2.2 / 1.17) / (2 * pi)
        self.assertAlmostEqual(result.line_impedance, z0)
        z = result.impedance
        torch.testing.assert_close(result.reflection, (z - z0) / (z + z0))

    def test_projecting_pin_against_explicit_finite_line(self):
        # 25.4 mm meshed cable, voltage reconstructed at the interior
        # plane, then translated to the mouth. "proud", level 2, in
        # experiments/lab/coax/controls.csv. Again convert to monopole mS.
        state = DefaultSolver().solve_monopole(
            height=0.1016,
            radius=0.000315,
            frequency_hz=0.43 * 299.8e6 / 0.2032,
            feed=CoaxialFeed(0.00063, 0.00185, 2.3, pin_height=0.001),
            jacket=Jacket(0.00185, 2.3),
        )
        self.assertLess(abs(1000 * state.current.item() - 2 * (15.15658626 - 3.4965043j)), 0.002)
        self.assertLess(abs(state.radiated_power() / state.accepted_power - 1), 1e-3)

    def test_flush_shoulder_over_the_aperture(self):
        # The metal base caps part of the annulus. Lift the base 1 um
        # and solve again with air in the newly exposed space.
        kw = dict(VACUUM, radius=0.0015)
        flush = DefaultSolver().solve_monopole(**kw)
        raised = DefaultSolver().solve_monopole(
            **dict(kw, feed=replace(kw["feed"], pin_height=1e-6))
        )
        self.assertLess(abs(flush.impedance - raised.impedance), 0.02)
        self.assertLess(abs(flush.radiated_power() / flush.accepted_power - 1), 1e-3)

    def test_ground_disk_and_shoulder(self):
        # Bare 125 mm rod over a 100 mm disk. Separate sparse assembly
        # at level 2 in experiments/lab/screen/bare.csv.
        result = DefaultSolver().solve_monopole(
            height=0.125,
            radius=0.0005,
            feed=CoaxialFeed(0.000625, 0.002095, 2.1),
            screen_radius=0.1,
            frequency_hz=599.6e6,
        )
        self.assertLess(abs(result.impedance.item() - (23.638084 + 12.286832j)), 0.003)
        above, below = result.far_field([[0.8, 0, 0.6], [0.8, 0, -0.6]])
        self.assertGreater(above.norm(), below.norm())
        self.assertGreater(below.norm(), 0)
        self.assertGreater(checks.symmetry(above[2], below[2], parity="even").max_abs, 0.01)
        self.assertLess(abs(result.radiated_power() / result.accepted_power - 1), 1e-3)
        balance = checks.power_balance(result)
        self.assertEqual(balance.dissipated_w, 0)
        self.assertEqual(balance.ground_w, 0)
        self.assertLess(balance.residual_w.abs(), 1e-3 * balance.accepted_w)

    def test_translated_line_and_peak_phasors(self):
        f = VACUUM["frequency_hz"]
        feed = replace(VACUUM["feed"], epsilon_r=2.1)
        beta = K_PER_HZ * f * sqrt(feed.epsilon_r)
        base = DefaultSolver().solve_monopole(**dict(VACUUM, feed=feed), voltage=0.7 - 0.1j)
        z0 = base.line_impedance
        directions = [[0.8, 0, 0.6]]
        for angle in (pi / 2, -pi / 4):
            # Transfer the same physical drive by the lossless line ABCD
            # matrix. Both the far field and the power must be unchanged.
            plane = replace(feed, reference_distance=angle / beta)
            v = base.voltage * cos(angle) + 1j * z0 * base.current * sin(angle)
            i = base.current * cos(angle) + 1j * base.voltage * sin(angle) / z0
            moved = DefaultSolver().solve_monopole(**dict(VACUUM, feed=plane), voltage=v)
            torch.testing.assert_close(moved.current, i)
            torch.testing.assert_close(moved.reflection, base.reflection * np.exp(-2j * angle))
            torch.testing.assert_close(moved.accepted_power, base.accepted_power)
            torch.testing.assert_close(moved.far_field(directions), base.far_field(directions))

    def test_dielectric_work_and_derivatives(self):
        voltage = torch.tensor(0.5 - 0.25j, dtype=torch.complex128, requires_grad=True)
        er = torch.tensor(2.3, dtype=torch.float64, requires_grad=True)
        with torch.device("meta"):
            state = DefaultSolver().solve_monopole(
                **VACUUM, jacket=Jacket(0.0022, er - 0.1j), voltage=voltage, screen_radius=0.04
            )
        heat = state.absorbed_power()
        self.assertGreater(heat, 0)
        total = heat + state.radiated_power()
        self.assertLess(abs(total / state.accepted_power - 1), 1e-3)
        dv, de = torch.autograd.grad(total, (voltage, er), retain_graph=True)
        (work,) = torch.autograd.grad(state.accepted_power, (er,))
        torch.testing.assert_close(dv, 2 * total / voltage.conj())
        self.assertGreater(abs(work), 1e-7)
        torch.testing.assert_close(de, work, rtol=1e-3, atol=1e-9)

    def test_bad_port_or_geometry(self):
        self.assertFalse(hasattr(NEC2(), "solve_monopole"))
        feed = VACUUM["feed"]
        live = torch.tensor(0.001, requires_grad=True)
        for key, values in {
            "feed": (
                None,
                replace(feed, pin_radius=0),
                replace(feed, wall_radius=feed.pin_radius),
                replace(feed, epsilon_r=1 - 0.1j),
                replace(feed, epsilon_r=0),
                replace(feed, pin_height=VACUUM["height"]),
                replace(feed, pin_height=live),
                replace(feed, reference_distance=float("nan")),
                replace(feed, reference_distance=[1]),
                replace(feed, reference_distance=live),
            ),
            "screen_radius": (feed.wall_radius, 0, live),
            "radius": (live, feed.wall_radius, 0.003),
            "voltage": (0, True),
            "frequency_hz": (0, 1e12),
            "level": (0, False),
            "limit_bytes": (100, None),
        }.items():
            for value in values:
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    DefaultSolver().solve_monopole(**{**VACUUM, key: value})
        raised = replace(feed, pin_radius=0.0015, pin_height=0.001)
        with self.assertRaisesRegex(ValueError, "intersects"):
            DefaultSolver().solve_monopole(
                **dict(VACUUM, feed=raised), jacket=Jacket(0.002, 2, start=0)
            )
        with self.assertRaisesRegex(ValueError, "max_matrix_bytes"):
            DefaultSolver(max_matrix_bytes=100).solve_monopole(**VACUUM)


class Analytic(unittest.TestCase):
    def test_port_modes(self):
        feed = CoaxialFeed(1.0, 2.3, 2.1)
        rule = _meridian._rule(1)
        edges, air = _meridian._edges([0, 1.0, 2.3], 1.0, 0.1, rule)
        i, j = np.searchsorted(edges, [1.0, 2.3])
        kr, mr = _meridian._line(edges, rule.degree, air, True)
        a = _coax.match(kr[i:j], mr[i:j], 0.1, feed)
        # A spatially constant trace contains only the TEM mode.
        trace = torch.ones_like(a.drive)
        torch.testing.assert_close(
            a.operator @ trace, a.impedance / 2 * a.drive, atol=1e-10, rtol=1e-9
        )
        torch.testing.assert_close(a.average @ trace, trace[0])
        # First zero of J0(x) Y0(2.3x) - Y0(x) J0(2.3x).
        self.assertAlmostEqual(a.cutoff, 2.396254749929489, delta=2e-5)
        with self.assertRaisesRegex(ValueError, "higher propagating"):
            _coax.match(kr[i:j], mr[i:j], 2.0, feed)

    def test_asymmetric_radiation_phase(self):
        # One offset electric current element in vacuum. A mirror source
        # or opposite propagation sign would change its angular phase.
        p, k, shift, moment = 4, 4.0, 0.17, 0.021 - 0.043j
        r = np.linspace(0, 1.5, 121)
        z = np.r_[np.linspace(-1.5, 0, 121), np.linspace(0, 1.5, 121)]
        d = np.hypot(r[:, None], z - shift)
        q = moment / 2 * r[:, None] ** 2 * (1 + 1j * k * d) * np.exp(-1j * k * d) / d**3
        field = Field(
            Section(2 * z[121 + 32], r[24], 0),
            k,
            p,
            r,
            z,
            r[104],
            z[121 + 112],
            torch.from_numpy(q),
            torch.tensor(0j),
            torch.tensor(0.0),
            0.0,
            air_below=-z[24],
        )
        view = np.array([[1, 0, 0], [0.8, 0, -0.6], [0.48, 0.64, 0.6]])
        expected = 1j * k * ETA * moment / (4 * pi) * (view * view[:, 2:] - [0, 0, 1])
        expected *= np.exp(1j * k * shift * view[:, 2:])
        np.testing.assert_allclose(_radiation.far(field, view), expected, rtol=2e-6, atol=1e-12)
        power = k**2 * ETA * abs(moment) ** 2 / (12 * pi)
        self.assertAlmostEqual(_radiation.radiated(field).item() / power, 1, delta=2e-6)
