"""End-to-end design solves that mix thin wires, round conductors and dielectric solids."""

import math
from unittest import TestCase, mock

import numpy as np
import torch

from antsolve import NEC2, DefaultSolver, diagnostics
from antsolve.design import PerfectGround, Point, Voltage, mesh_for, solve, wire
from antsolve.design import diagnostics as design_checks
from antsolve.solvers.joint import _design, cube, round_dipole

HZ = 435e6
TIP, GAP = 0.17, 0.007  # dipole half length and half feed span along z, in metres
LOOK = dict(azimuth_deg=20.0, elevation_deg=35.0)
ROUND_ARMS = dict(lower=1, upper=1)
ROUND_MAST = dict(mast=1)
# Feed ohms and linear gain toward LOOK for the wire dipole beside its m=1 mast, from an
# independent axial-separation integration (16-point wire and panel rules, 48 around, order 12).
ANCHOR_OHM = 51.2355699602164 + 40.88716464388233j
ANCHOR_GAIN = 1.4854627574040071


def dipole(*, flip=False, peak_v=1.0):
    """Two z arms. The voltage rises toward +z unless the terminals are flipped."""
    low, high = Point(0, 0, -GAP), Point(0, 0, GAP)
    wires = dict(
        lower=wire(Point(0, 0, -TIP), low, radius=0.001),
        upper=wire(high, Point(0, 0, TIP), radius=0.001),
    )
    return wires, Voltage(high, low, peak_v) if flip else Voltage(low, high, peak_v)


def beside(name, x, y, low, high, radius):
    """The dipole with one more unconnected conductor parallel to z."""
    wires, source = dipole()
    wires[name] = wire(Point(x, y, low), Point(x, y, high), radius=radius)
    return wires, source


def with_mast(y=0.068, radius=0.008):
    return beside("mast", 0, y, -0.8, 0.1, radius)


def cuts(wires, source, round_orders=None):
    counts = {name: (30 if name == "mast" else 6,) for name in wires}
    return mesh_for(wires, source, counts=counts, drive_parts=2, round_orders=round_orders)


def run(wires, source, round_orders=None, **options):
    return solve(wires, source, frequency_hz=HZ, mesh=cuts(wires, source, round_orders), **options)


def balance(solution):
    """Radiated plus absorbed power as a fraction of the accepted power."""
    work = solution.radiated_power_w(order=16) + solution.absorbed_power_w(order=16)
    return (work / solution.accepted_power_w).item()


class CoupledDesign(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mixed = run(*with_mast(), ROUND_MAST)

    def test_round_mast_beside_wire_dipole(self):
        s, mesh = self.mixed, self.mixed.mesh
        self.assertEqual(mesh.round_orders, (("mast", 1),))
        lengths = {name: [] for name in ("lower", "upper", "mast")}
        for part in mesh.segments[:-2]:
            lengths[part.wire].append(part.end - part.start)
        mast = torch.tensor(lengths["mast"])
        # Quadratic grading shortens the panels at both open rims only on the surface.
        torch.testing.assert_close(mast, mast.flip(0))
        self.assertLess(4 * mast[0], mast[14])
        torch.testing.assert_close(torch.tensor(lengths["lower"]), torch.full((6,), 1 / 6))
        self.assertEqual(s.segment_currents_a.shape, (mesh.segment_count,))
        self.assertEqual(s.voltage_v, 1.0)
        gain = s.gain(azimuth_deg=[0.0, 90.0, 180.0], elevation_deg=0.0)
        self.assertTrue(gain.shape == (3,) and bool((gain > 0).all()))
        self.assertEqual(float(s.absorbed_power_w(order=16)), 0.0)
        self.assertAlmostEqual(balance(s), 1.0, delta=2e-4)
        # Removing the mast moves the feed far outside the anchor tolerance.
        alone = run(*dipole()).impedance_ohm
        self.assertGreater(float(abs(s.impedance_ohm - alone)), 1e-2 * float(abs(alone)))

    def test_round_mast_anchor(self):
        z, gain = self.mixed.impedance_ohm, float(self.mixed.gain(**LOOK))
        torch.testing.assert_close(z, z.new_tensor(ANCHOR_OHM), rtol=1e-6, atol=0)
        self.assertAlmostEqual(gain, ANCHOR_GAIN, delta=1e-6 * ANCHOR_GAIN)

    def test_round_dipole_matches_surface_solver(self):
        s = run(*dipole(), ROUND_ARMS)
        port = round_dipole((0, 0, -TIP), (0, 0, TIP), 0.001, 2 * GAP, arm=6, parts=2, m=1, grading=2)
        system = DefaultSolver().prepare_surfaces(port, frequency_hz=HZ, order=11, mutual_order=8)
        direct = system.solve(voltage=1.0)
        torch.testing.assert_close(s.feed_current_a, direct.current.reshape(()), rtol=1e-8, atol=0)
        torch.testing.assert_close(
            s.radiated_power_w(order=16), direct.radiated_power(order=16).reshape(()), rtol=1e-8, atol=0
        )
        self.assertAlmostEqual(balance(s), 1.0, delta=2e-4)

    def test_flipped_terminals_and_complex_voltage(self):
        phase = 0.6 + 0.8j
        a = run(*dipole(), ROUND_ARMS)
        b = run(*dipole(flip=True, peak_v=-phase), ROUND_ARMS)
        # The same physical rise toward +z, scaled by one complex factor.
        torch.testing.assert_close(b.impedance_ohm, a.impedance_ohm, rtol=1e-9, atol=1e-14)
        torch.testing.assert_close(b.feed_current_a, -phase * a.feed_current_a, rtol=1e-9, atol=1e-14)
        torch.testing.assert_close(  # the twelve arm segments
            b.segment_currents_a[:12], phase * a.segment_currents_a[:12], rtol=1e-8, atol=1e-14
        )
        for x, y in zip(b.far_field(**LOOK), a.far_field(**LOOK), strict=True):
            torch.testing.assert_close(x, phase * y, rtol=1e-8, atol=1e-12)

    def test_live_wire_stem_beside_driven_tube(self):
        def layout(top):
            return beside("stem", 0.05, 0, -0.1, top, 0.001)

        counts = dict(lower=(3,), upper=(3,), stem=(6,))
        mesh = mesh_for(*layout(0.12), counts=counts, round_orders=dict(lower=0, upper=0))

        def feed(top):
            current = solve(*layout(top), frequency_hz=HZ, mesh=mesh).feed_current_a
            return torch.stack((current.real, current.imag))

        top = torch.tensor(0.12, dtype=torch.float64, requires_grad=True)
        value = feed(top)
        slope = torch.stack([torch.autograd.grad(v, top, retain_graph=True)[0] for v in value])
        with torch.no_grad():
            difference = (feed(top + 1e-5) - feed(top - 1e-5)) / 2e-5
        self.assertTrue((slope.abs() > 1e-3 * value.abs().max()).all())
        torch.testing.assert_close(slope, difference, rtol=1e-4, atol=1e-9)

    def test_fixed_mesh_follows_a_moved_mast(self):
        moved = with_mast(y=0.09)
        reused = solve(*moved, frequency_hz=HZ, mesh=self.mixed.mesh).feed_current_a
        fresh = run(*moved, ROUND_MAST).feed_current_a
        torch.testing.assert_close(reused, fresh, rtol=1e-12, atol=0)
        self.assertGreater(float(abs(reused - self.mixed.feed_current_a)), 0)

    def test_dielectric_block_beside_wire_and_tube(self):
        block = cube((0.05, -0.05, 0.05), 0.04, 2)
        air = run(*with_mast(), ROUND_MAST, dielectrics={"block": (block, 1.0)})

        def loaded(loss):  # relative permittivity 4 - 1j * loss
            eps = torch.complex(torch.full_like(loss, 4.0), -loss)
            return run(*with_mast(), ROUND_MAST, dielectrics={"block": (block, eps)})

        loss = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
        lossy = loaded(loss)
        base = self.mixed.feed_current_a
        shift = abs(lossy.feed_current_a - base)
        # Unit permittivity is transparent up to the coarse boundary mesh.
        self.assertLess(float(abs(air.feed_current_a - base)), 0.5 * shift.item())
        heat = lossy.absorbed_power_w(order=16)
        self.assertGreater(heat.item(), 0)
        self.assertAlmostEqual(balance(lossy), 1.0, delta=2e-4)
        (slope,) = torch.autograd.grad(heat, loss)
        with torch.no_grad():
            high, low = (loaded(loss + d).absorbed_power_w(order=16) for d in (1e-4, -1e-4))
        self.assertNotEqual(float(slope), 0.0)
        torch.testing.assert_close(slope, (high - low) / 2e-4, rtol=1e-4, atol=0)

    def test_dielectric_heat_functional_derivatives(self):
        block = cube((0.05, -0.05, 0.05), 0.04, 2)

        def heat(loss):
            eps = 4 * (1 - 1j * loss)
            s = run(*dipole(), round_orders, dielectrics={"block": (block, eps)})
            return torch.stack([s.absorbed_powers_w(order=o)["block"] for o in (16, None)])

        for round_orders in (ROUND_ARMS, None):
            with self.subTest(round_orders=round_orders):
                loss = torch.tensor(0.125, dtype=torch.float64, requires_grad=True)
                slopes = torch.autograd.functional.jacobian(heat, loss, strict=True)
                with torch.no_grad():
                    centered = (heat(loss + 1e-4) - heat(loss - 1e-4)) / 2e-4
                torch.testing.assert_close(slopes, centered, rtol=1e-4, atol=0)
                for derivative in (torch.func.jacrev, torch.func.jacfwd):
                    torch.testing.assert_close(
                        derivative(heat)(loss.detach()), slopes, rtol=1e-7, atol=0
                    )

    def test_heat_and_box_flux_of_detached_lossy_cube(self):
        center = (0.0, 0.100, 0.050)  # the 0.1 m box below holds the cube and none of the dipole
        s = run(*dipole(), dielectrics={"block": (cube(center, 0.07, 2), 2 - 0.2j)})
        parts = s.absorbed_powers_w(order=16)
        self.assertEqual(list(parts), ["block"])
        heat, accepted = float(parts["block"]), float(s.accepted_power_w)
        self.assertAlmostEqual(float(s.absorbed_power_w(order=16)), heat, delta=1e-12 * heat)
        self.assertGreater(heat, 1e-3 * accepted)  # omitting the heat would break the balances
        self.assertLess(float(design_checks.power_balance(s).residual_w.abs()), 2e-4 * accepted)
        dissipated = diagnostics.power_balance(s, orders=(12, 16)).dissipated_w
        self.assertAlmostEqual(float(dissipated), heat, delta=1e-9 * heat)
        flux = design_checks.box_flux(s, center_m=center, half_size_m=0.050, orders=(12, 18))
        self.assertAlmostEqual(flux.expected_w, -heat, delta=1e-9 * heat)
        self.assertAlmostEqual(flux.outward_w, -heat, delta=1e-4 * heat)

    def test_clearance_limit_survives_translation(self):
        class Reached(Exception):
            pass

        def attempt(y, mast_y):
            # A round mast along x crosses beside the voltage span, its nearest filament.
            low, high = Point(0, y, -GAP), Point(0, y, GAP)
            wires = dict(
                lower=wire(Point(0, y, -TIP), low, radius=0.001),
                upper=wire(high, Point(0, y, TIP), radius=0.001),
                mast=wire(Point(-0.1, mast_y, 0), Point(0.1, mast_y, 0), radius=0.008),
            )
            source, counts = Voltage(low, high, 1.0), dict(lower=(2,), upper=(2,), mast=(6,))
            mesh = mesh_for(wires, source, counts=counts, round_orders=ROUND_MAST)
            # Stop after the clearance check instead of paying for a solve.
            with mock.patch.object(_design._routes, "lower", side_effect=Reached):
                solve(wires, source, frequency_hz=HZ, mesh=mesh)

        for y, touching, clear in ((0.0, 0.010, 0.010001), (1.0, 1.010, 1.010001)):
            with self.subTest(y=y):
                with self.assertRaisesRegex(ValueError, "clearance between voltage span and mast"):
                    attempt(y, touching)
                with self.assertRaises(Reached):
                    attempt(y, clear)

    def test_solid_names_follow_one_mapping_traversal(self):
        class ReverseKeys(dict):
            def __iter__(self):
                return reversed(self)

        solids = dict(
            lossy=(cube((0.0, 0.100, 0.050), 0.05, 2), 2 - 0.3j),
            transparent=(cube((0.0, -0.100, -0.050), 0.05, 2), 1.0),
        )
        expected, s = (run(*dipole(), dielectrics=d) for d in (solids, ReverseKeys(solids)))
        want, heat = expected.absorbed_powers_w(order=8), s.absorbed_powers_w(order=8)
        self.assertGreater(float(want["lossy"]), 100 * abs(float(want["transparent"])))
        scale = float(want["lossy"])
        for name, (lowest, highest) in expected._solid_bounds().items():
            self.assertAlmostEqual(float(heat[name]), float(want[name]), delta=1e-6 * scale)
            np.testing.assert_array_equal(s._solid_bounds()[name][0], lowest)
            np.testing.assert_array_equal(s._solid_bounds()[name][1], highest)

    def test_zero_heat_keeps_gradient_without_solids(self):
        tip = torch.tensor(TIP, dtype=torch.float64, requires_grad=True)
        wires, source = with_mast()
        wires["upper"] = wire(source.plus, Point(0, 0, tip), radius=0.001)
        plain = mesh_for(wires, source, counts=dict(lower=(6,), upper=(6,), mast=(10,)))
        for mesh in (plain, self.mixed.mesh):
            with self.subTest(round_orders=mesh.round_orders):
                heat = solve(wires, source, frequency_hz=HZ, mesh=mesh).absorbed_power_w()
                (slope,) = torch.autograd.grad(heat, tip)
                self.assertEqual((heat.item(), slope.item()), (0.0, 0.0))

    def test_surface_ring_samples_filaments_only(self):
        with self.assertRaisesRegex(ValueError, "not round surfaces"):
            design_checks.surface_ring(self.mixed, wire="mast", leg=0, position_m=0.45)
        with self.assertRaisesRegex(ValueError, "wire name"):  # the voltage span has no name
            design_checks.surface_ring(self.mixed, wire=None, leg=0, position_m=GAP)
        ring = design_checks.surface_ring(self.mixed, wire="upper", leg=0, position_m=0.08)
        self.assertEqual((ring.radius_m, ring.samples), (0.001, 32))
        self.assertTrue(math.isfinite(ring.axial_rms_v_per_m) and ring.axial_rms_v_per_m > 0)

    def test_round_selection_guards(self):
        selections = (
            (dict(upper=1), "all round or all sinusoidal"),  # the driven chain is one surface
            (dict(lower=1, upper=2), "same angular order"),
            (dict(boom=1), "must name ordinary wires"),
            (dict(mast=-1), "integers from 0 to 9"),
            (dict(mast=1.5), "integers from 0 to 9"),
        )
        for orders, message in selections:
            with self.subTest(orders=orders), self.assertRaisesRegex(ValueError, message):
                cuts(*with_mast(), orders)

    def test_unsupported_round_solves(self):
        mast, mesh = with_mast(), self.mixed.mesh
        live = torch.tensor(0.008, dtype=torch.float64, requires_grad=True)
        rod = beside("rod", 0.0025, 0, -0.1, 0.1, 0.001)  # 0.5 mm of air to the 1 mm wires
        inside = {"block": (cube((0.0, 0.0, 0.0), 0.04, 1), 2.0)}  # encloses the feed
        small = DefaultSolver(max_matrix_bytes=16)
        cases = dict(
            nec2=(lambda: NEC2().solve(*mast, frequency_hz=HZ, mesh=mesh), "the default solver"),
            ground=(lambda: run(*mast, ROUND_MAST, ground=PerfectGround()), "require free space"),
            subdivisions=(lambda: run(*mast, ROUND_MAST, subdivisions=2), "subdivisions=1"),
            sweep=(lambda: solve(*mast, frequency_hz=[HZ, 2 * HZ], mesh=mesh), "one fixed frequency"),
            live_surface=(lambda: run(*with_mast(radius=live), ROUND_MAST), "fixed endpoints"),
            air_gap=(lambda: run(*rod, dict(rod=0)), "too little clearance between lower and rod"),
            enclosed=(lambda: run(*dipole(), dielectrics=inside), r"wire segment \d+ .*dielectric"),
            budget=(
                lambda: small.solve(*dipole(), frequency_hz=HZ, mesh=cuts(*dipole(), ROUND_ARMS)),
                "exceeding max_matrix_bytes=16",
            ),
        )
        for name, (attempt, message) in cases.items():
            with self.subTest(name), self.assertRaisesRegex(ValueError, message):
                attempt()
