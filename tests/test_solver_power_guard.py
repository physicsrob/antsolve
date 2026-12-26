"""Signed power and independently integrated radiation above passive ground."""

from dataclasses import replace
import math
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import warnings

import torch

import antsolve
from antsolve.design import Point, SeriesLoad, Soil, Voltage, mesh_for, solve, wire
from antsolve.design.diagnostics import air_power, power_balance
from antsolve.solvers import passivity

SOIL = Soil(80, 4)
DECK = """CE Uniform low dipole
GW 1 21 -5.1 0 .7 5.1 0 .7 .001
GE
FR 0 1 0 0 14.2
GN 0 0 0 0 80 4
EX 0 1 11 0 1
RP 0 46 37 1002 0 0 2 10
EN
"""


def dipole(h, half=5.1):
    a, b = Point(-0.01, 0, h), Point(0.01, 0, h)
    return {
        "left": wire(Point(-half, 0, h), a, radius=0.001),
        "right": wire(b, Point(half, 0, h), radius=0.001),
    }, Voltage(a, b)


class AirPowerTests(unittest.TestCase):
    def test_excess_over_soil_on_a_stable_mesh(self):
        layout = dipole(0.7)
        mesh = mesh_for(*layout, counts={"left": (10,), "right": (10,)})
        with self.assertWarnsRegex(antsolve.AccuracyWarning, r"14.2 MHz.*upward radiation.*GN 2"):
            study = antsolve.design.optimize_mesh(
                *layout,
                mesh=mesh,
                frequency_hz=14.2e6,
                ground=SOIL,
                directions=((90, 30), (90, 60)),
                stability=0.01,
                max_solves=4,
            )
        self.assertTrue(study.met)
        self.assertEqual(study.solution.ground_model, "reflection")
        with patch.object(antsolve.DefaultSolver, "prepare", side_effect=AssertionError("new solve")):
            p = air_power(study.solution, orders=(24, 48))
        self.assertAlmostEqual(p.accepted_w.item(), 0.00482495536, delta=1e-10)
        self.assertAlmostEqual(p.upward_w.item(), 0.00874231215, delta=1e-10)
        self.assertLess(abs(p.quadrature_change_w.item()), 5e-11)
        self.assertTrue(p.exceeds_bound)
        self.assertFalse(p.nonpositive_input)
        with self.assertRaisesRegex(ValueError, "free space"):
            power_balance(study.solution)

    def test_load_loss_is_unavailable_for_radiation(self):
        wires, source = dipole(0.7)
        resistor = SeriesLoad(source.minus, source.plus, resistance_ohm=12)
        with warnings.catch_warnings(record=True) as alerts:
            warnings.simplefilter("always", antsolve.AccuracyWarning)
            station = solve(
                wires, source, frequency_hz=[14.2e6, 14.21e6], ground=SOIL, loads=(resistor,)
            )
        self.assertEqual(sum(w.category is antsolve.AccuracyWarning for w in alerts), 1)
        p = air_power(station)
        self.assertEqual(tuple(p.upward_w.shape), (2,))
        self.assertTrue((p.upward_w < p.accepted_w).all())
        self.assertTrue((p.available_w > 0).all())
        torch.testing.assert_close(p.available_w, p.accepted_w - station.load_loss_w)
        torch.testing.assert_close(p.excess_w, p.upward_w - p.available_w)
        self.assertTrue(p.exceeds_bound.all())

    def test_valid_lossy_solution_and_negative_input(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            for ground, model in [(Soil(13, 0.005), "reflection"), (SOIL, "sommerfeld")]:
                s = solve(*dipole(0.7), frequency_hz=14.2e6, ground=ground, ground_model=model)
                p = air_power(s)
                self.assertLess(p.excess_w, 0)
                self.assertFalse(p.exceeds_bound or p.nonpositive_input)
            with self.assertRaisesRegex(ValueError, "Soil"):
                air_power(solve(*dipole(0.7), frequency_hz=14.2e6))
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "nonpositive accepted power"):
            s = solve(*dipole(0.6), frequency_hz=14.2e6, ground=SOIL)
        p = air_power(s)
        self.assertTrue(p.nonpositive_input)
        self.assertLess(p.available_w, 0)
        self.assertGreater(p.upward_w, 0)
        self.assertFalse(p.exceeds_bound)

    def test_angular_resolution_and_noisy_estimates(self):
        # Integrate cos²(theta) and sin²(phi) over a hemisphere. Use the
        # solution's units even when they differ from the installed kernels.
        def project(theta, phi):
            return theta.cos().to(torch.complex128), 1j * phi.sin()

        spot = solve(*dipole(1.0), frequency_hz=14.2e6, ground=Soil(13, 0.005))
        provider = SimpleNamespace(far_field=project, batch_size=7)
        profile = replace(spot._profile, eta=150.0, radians_per_degree=0.02)
        sample = replace(spot, _fields=provider, _profile=profile)
        exact = 2 * math.pi * (1 / 3 + 1 / 2) / (2 * profile.eta)
        low = air_power(sample, orders=(4, 8))
        self.assertAlmostEqual(low.upward_w.item(), exact, places=14)
        self.assertAlmostEqual(low.coarse_upward_w.item(), exact, places=14)
        self.assertGreater(low.minimum_order, 8)
        self.assertGreater(low.excess_w, 0)
        self.assertFalse(low.exceeds_bound)
        enough = air_power(sample)
        self.assertTrue(enough.exceeds_bound)
        unstable = replace(enough, coarse_upward_w=enough.upward_w * 0.6)
        self.assertFalse(unstable.exceeds_bound)
        slight = replace(enough, accepted_w=enough.upward_w * 0.9999)
        self.assertFalse(slight.exceeds_bound)
        zero = replace(enough, accepted_w=enough.upward_w * 0)
        self.assertTrue(zero.nonpositive_input)
        self.assertFalse(zero.exceeds_bound)
        far = replace(sample, _hz=spot.frequency_hz * 20)
        self.assertGreater(air_power(far).minimum_order, enough.minimum_order)

    def test_no_automatic_claim_when_required_order_exceeds_the_budget(self):
        with patch.object(passivity, "_upward", side_effect=AssertionError("large layout")):
            station = solve(*dipole(200), frequency_hz=14.2e6, ground=Soil(13, 0.005))
        with patch.object(type(station), "far_field") as project:
            with self.assertRaisesRegex(ValueError, "128"):
                air_power(station)
            project.assert_not_called()
        p = air_power(station, orders=(12, 24))
        self.assertGreater(p.minimum_order, 128)
        self.assertFalse(p.exceeds_bound)

    def test_automatic_projection_leaves_forward_and_reverse_ad_alone(self):
        mesh = mesh_for(*dipole(0.1, 0.25), counts={"left": (5,), "right": (5,)})

        def measure(h):
            return solve(
                *dipole(h, 0.25), frequency_hz=300e6, ground=Soil(13, 0.005), mesh=mesh
            ).impedance_ohm.real

        original = passivity.far_field

        def checked(*args):
            pair = original(*args)
            for field in pair:
                self.assertFalse(field.requires_grad)
                self.assertIsNone(torch.autograd.forward_ad.unpack_dual(field).tangent)
            return pair

        h = torch.tensor(0.1, dtype=torch.float64, requires_grad=True)
        with patch.object(passivity, "far_field", side_effect=checked) as projector:
            z = measure(h)
            (g,) = torch.autograd.grad(z, h)
            self.assertGreater(abs(g.item()), 1.0)
            torch.testing.assert_close(torch.func.jacrev(measure)(h), g)
            torch.testing.assert_close(torch.func.jacfwd(measure)(h), g)
            value, slope = torch.func.jvp(measure, (h,), (torch.ones_like(h),))
            torch.testing.assert_close(value, z)
            torch.testing.assert_close(slope, g)
            self.assertEqual(projector.call_count, 4)
        with patch.object(passivity, "check", return_value=False):
            control = measure(h)
            torch.testing.assert_close(control, z)
            torch.testing.assert_close(torch.autograd.grad(control, h)[0], g)

    def test_default_deck_diagnostic_preserves_report_and_compatibility(self):
        with self.assertWarnsRegex(antsolve.AccuracyWarning, "upward radiation"):
            run = antsolve.simulate(DECK)
        self.assertNotIn("upward radiation", run.listing)
        pattern = run.results[0].observations[0].pattern
        self.assertAlmostEqual(
            pattern.average_gain * pattern.solid_angle_sr / (4 * math.pi), 1.814, delta=0.001
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error", antsolve.AccuracyWarning)
            antsolve.compat.simulate(DECK)

    def test_one_warning_per_job_and_no_implicit_passivity_assumptions(self):
        excite = "EX 0 1 11 0 1"
        data = DECK.replace("RP 0 46 37 1002 0 0 2 10", "XQ")
        with warnings.catch_warnings(record=True) as alerts:
            warnings.simplefilter("always", antsolve.AccuracyWarning)
            antsolve.simulate(data.replace("FR 0 1 0 0 14.2", "FR 0 2 0 0 14.2 .01"))
        self.assertEqual(sum(w.category is antsolve.AccuracyWarning for w in alerts), 1)
        with patch.object(passivity, "check", side_effect=AssertionError("ineligible drive")):
            for alternative in (
                data.replace("80 4", "80 4 13 .005 10 0").replace("XQ", "XQ\nRP 2 1 1 1000 60 0"),
                data.replace(excite, excite + "\nEX 0 1 4 0 1"),
                data.replace(excite, "EX 1 1 1 0 30 0 0"),
                data.replace(excite, "LD 4 1 11 11 -0.5\n" + excite),
                data.replace(excite, excite + "\nTL 1 1 1 4 50 .21"),
                data.replace("GN 0 0 0 0 80 4", "GN 0 16 0 0 80 4 1 .001"),
            ):
                with self.subTest(alternative=alternative):
                    antsolve.simulate(alternative)
