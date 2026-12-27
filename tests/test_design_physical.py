"""Antenna dimensions, differentiable parameters and physical connectivity."""

from dataclasses import dataclass, replace
import unittest
import warnings

import torch
from torch.autograd import forward_ad

from tests.fixtures.antennas import dipole, doublet, yagi
from antsolve.design import solve
from antsolve.design.physical import Point, Soil, Voltage, scalar, validate, wire


class PhysicalTests(unittest.TestCase):
    def setUp(self):
        self.a, self.b, self.c, self.d = (Point(x, 0, 0) for x in range(4))
        self.wires = {
            "left": wire(self.a, self.b, radius=0.01),
            "right": wire(self.c, self.d, radius=0.01),
        }
        self.source = Voltage(self.b, self.c)

    def test_scalar_and_point_keep_gradients_on_cpu(self):
        x = torch.tensor(2.0, dtype=torch.float32, requires_grad=True)
        with torch.device("meta"):
            point = Point(x, 2 * x, 1)
            xyz = point.xyz()
        self.assertEqual(xyz.device.type, "cpu")
        self.assertEqual(xyz.dtype, torch.float64)
        self.assertEqual(xyz.tolist(), [2, 4, 1])
        self.assertEqual(torch.autograd.grad(xyz.sum(), x)[0].item(), 3)
        self.assertNotEqual(point, replace(point))
        for bad in (
            True,
            10**400,
            1j,
            "1",
            float("inf"),
            torch.tensor(float("nan")),
            torch.tensor([1]),
            torch.tensor(True),
            torch.tensor(1j),
            torch.tensor(0, device="meta"),
        ):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                scalar(bad)

    def test_voltage_and_soil(self):
        validate(self.wires, replace(self.source, peak_v=-1 + 2j))
        for bad in (
            0,
            True,
            "1",
            10**400,
            float("inf"),
            complex(1, float("nan")),
            torch.tensor(1.0),
        ):
            with self.subTest(peak_v=bad), self.assertRaises(ValueError):
                validate(self.wires, replace(self.source, peak_v=bad))
        Soil(13, 0.005)
        Soil(2, 0)
        with self.assertRaisesRegex(ValueError, "ground=None"):
            Soil(1, 0)
        for args in (
            (0, 1),
            (13, -1),
            (13, 10**400),
            (float("nan"), 1),
            (1, float("inf")),
            (True, 1),
            (torch.tensor(13.0, requires_grad=True), 0),
        ):
            with self.subTest(soil=args), self.assertRaises(ValueError):
                Soil(*args)

    def test_frozen_inputs_have_no_mutable_attribute_mapping(self):
        for value in (self.a, self.wires["left"], self.source, Soil(13, 0.005)):
            with self.subTest(value=value), self.assertRaises(TypeError):
                vars(value)

    def test_drive_radius_is_a_live_parameter(self):
        r = torch.tensor(0.01, dtype=torch.float64, requires_grad=True)
        wires = {k: replace(w, radius=r) for k, w in self.wires.items()}
        drive = validate(wires, self.source)
        self.assertEqual(torch.autograd.grad(drive, r)[0], 1)
        for other in (r.clone(), 0.02):
            wires["left"] = replace(wires["left"], radius=other)
            with self.assertRaisesRegex(ValueError, "ambiguous"):
                validate(wires, self.source)
            drive = validate(wires, replace(self.source, radius=2 * r))
            self.assertEqual(torch.autograd.grad(drive, r)[0], 2)
        for bad in (0, -1, float("nan")):
            with self.assertRaises(ValueError):
                validate(wires, replace(self.source, radius=bad))
            with self.assertRaises(ValueError):
                validate(dict(wires, extra=wire(self.a, self.d, radius=bad)), self.source)

    def test_radius_inference_before_dtype_conversion(self):
        def layout(r, s):
            return dict(
                left=replace(self.wires["left"], radius=r),
                right=replace(self.wires["right"], radius=s),
            )

        r = torch.tensor(0.01, dtype=torch.float32, requires_grad=True)
        other = r.detach().clone().requires_grad_()
        for mode in (torch.no_grad, torch.inference_mode):
            with self.subTest(mode=mode.__name__), mode():
                with self.assertRaisesRegex(ValueError, "ambiguous"):
                    validate(layout(r, other), self.source)
                for pair in ((r, r), (r.detach(), other.detach())):
                    self.assertEqual(validate(layout(*pair), self.source).item(), r.item())

    def test_forward_radius_slope_requires_a_unique_drive_in_either_order(self):
        wires, source = dipole()
        fixed = torch.tensor(0.001, dtype=torch.float64)

        def resistance(r, upper, drive, reverse=False):
            routes = dict(
                lower=replace(wires["lower"], radius=r), upper=replace(wires["upper"], radius=upper)
            )
            if reverse:
                routes = dict(reversed(routes.items()))
            return solve(
                routes, replace(source, radius=drive), max_length_m=0.025, frequency_hz=299_792_458
            ).impedance_ohm.real

        with forward_ad.dual_level():
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                )
                live = forward_ad.make_dual(fixed, torch.ones_like(fixed))
            for reverse in (False, True):
                for mode in (torch.enable_grad, torch.inference_mode):
                    with mode(), self.assertRaisesRegex(ValueError, "ambiguous"):
                        resistance(live, fixed, None, reverse)
            # A shared radius, an explicitly fixed drive, and a drive following
            # the lower arm describe three different physical changes.
            for radii in (
                lambda r: (r, r, None),
                lambda r: (r, fixed, fixed),
                lambda r: (r, fixed, r),
            ):
                h = 1e-7
                fd = (resistance(*radii(fixed + h)) - resistance(*radii(fixed - h))) / (2 * h)
                for reverse in (False, True):
                    slope = forward_ad.unpack_dual(resistance(*radii(live), reverse)).tangent
                    torch.testing.assert_close(slope, fd, rtol=1e-5, atol=1e-6)

    def test_joint_identity_survives_point_subclasses_with_value_equality(self):
        @dataclass(frozen=True)
        class NamedPoint(Point):
            name: str

        b = NamedPoint(1, 0, 0, "terminal")
        wires = self.wires | {"left": wire(self.a, b, radius=0.01)}
        validate(wires, Voltage(b, self.c))
        with self.assertRaisesRegex(ValueError, "share a Point"):
            validate(wires, Voltage(replace(b), self.c))
        separate = wire(replace(b), Point(1, 1, 0), radius=0.01)
        with self.assertRaisesRegex(ValueError, "contact"):
            validate(wires | {"other": separate}, Voltage(b, self.c))

    def test_explicit_tap_and_contact_after_motion(self):
        tap = Point(0.5, 0, 0)
        x = torch.tensor(-0.1, dtype=torch.float64)
        wires = dict(
            self.wires,
            left=wire(self.a, tap, self.b, radius=0.01),
            tap=wire(tap, Point(0.5, 1, 0), radius=0.01),
            other=wire(Point(x, -1, 0), Point(x, 1, 0), radius=0.01),
        )
        validate(wires, self.source)
        x.fill_(0.25)
        with self.assertRaisesRegex(ValueError, "contact"):
            validate(wires, self.source)

    def test_tangent_tip_at_an_acute_joint_after_translation(self):
        a, b, c, d = (Point(x, 1, 0) for x in range(4))
        wires = {
            "left": wire(a, b, radius=0.01),
            "right": wire(c, d, radius=0.01),
            "branch": wire(a, Point(0.25, 1.02, 0), radius=0.01),
        }
        with self.assertRaisesRegex(ValueError, "overlap"):
            validate(wires, Voltage(b, c))
        wires["branch"] = wire(a, Point(0.25, 1.0201, 0), radius=0.01)
        validate(wires, Voltage(b, c))

    def test_contacts_include_surfaces_self_crossings_and_source(self):
        def across(x, z=0):
            return wire(Point(x, -1, z), Point(x, 1, z), radius=0.01)

        validate(dict(self.wires, extra=across(0.5, 0.0201)), self.source)
        cases = {
            "coincident": wire(replace(self.a), Point(0, 1, 0), radius=0.01),
            "unmarked tap": wire(Point(0.5, 0, 0), Point(0.5, 1, 0), radius=0.01),
            "crossing": across(0.5),
            "tangent": across(0.5, 0.02),
            "surface overlap": across(0.5, 0.019),
            "end tangent": across(3.02),
            "active span": across(1.5),
            "passive bridge": wire(self.c, self.b, radius=0.01),
            "partial retrace": wire(self.a, Point(0.5, 0, 0), radius=0.01),
            "buried tip": wire(self.a, Point(0.25, 0.001, 0), radius=0.01),
            "parallel overlap": wire(Point(-1, 0, 0), Point(0.5, 0, 0), radius=0.01),
            "self crossing": wire(
                Point(0, 1, 0), Point(1, 2, 0), Point(1, 1, 0), Point(0, 2, 0), radius=0.01
            ),
        }
        for name, extra in cases.items():
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "contact|overlap"):
                validate(dict(self.wires, extra=extra), self.source)

    def test_terminals_and_invalid_legs(self):
        for source in (
            Voltage(self.b, self.b),
            Voltage(replace(self.b), self.c),
            Voltage(self.b, Point(20, 0, 0)),
            Voltage([1, 0, 0], self.c),
        ):
            with self.subTest(source=source), self.assertRaises(ValueError):
                validate(self.wires, source)
        for points in (
            (self.a,),
            (self.a, self.a),
            (self.a, replace(self.a)),
            (self.a, Point(float("nan"), 0, 0)),
            (self.a, (1, 0, 0)),
        ):
            with self.subTest(points=points), self.assertRaises(ValueError):
                validate(dict(self.wires, extra=wire(*points, radius=0.01)), self.source)


class ContactScreenTests(unittest.TestCase):
    def test_translated_tangency_and_the_first_error(self):
        def across(x, z):
            return wire(Point(x, 999, z), Point(x, 1001, z), radius=0.01)

        a, b, c, d = (Point(x - 2000, 1000, 1000) for x in range(4))
        wires = {"left": wire(a, b, radius=0.01), "right": wire(c, d, radius=0.01)}
        validate(dict(wires, extra=across(-1999.5, 1000.0201)), Voltage(b, c))
        extra = dict(late=across(-1997.5, 1000), early=across(-1999.5, 1000.02))
        with self.assertRaisesRegex(ValueError, "between left and early, share"):
            validate(wires | extra, Voltage(b, c))

    def test_largest_coordinates_do_not_warn(self):
        # The gaps are below the rounding of the largest double, hence contact.
        a, b, c, d = (Point(1.7976931348623157e308, y, 0) for y in range(4))
        wires = {"left": wire(a, b, radius=0.01), "right": wire(c, d, radius=0.01)}
        with warnings.catch_warnings(), self.assertRaisesRegex(ValueError, "contact"):
            warnings.simplefilter("error")
            validate(wires, Voltage(b, c))


class LayoutTests(unittest.TestCase):
    def test_centered_vertical_elements(self):
        for factory, length, x in ((dipole, 0.50, 0), (yagi, 0.49, 0.2)):
            wires, source = factory()
            self.assertEqual(validate(wires, source).item(), 0.001)
            self.assertIs(wires["lower"].points[-1], source.minus)
            self.assertIs(wires["upper"].points[0], source.plus)
            points = wires["lower"].points + wires["upper"].points
            self.assertEqual(
                [p.xyz().tolist() for p in points],
                [[x, 0, z] for z in (-length / 2, -length / 42, length / 42, length / 2)],
            )
        self.assertEqual(tuple(wires), ("reflector", "lower", "upper", "director"))
        for name, x, half in (("reflector", 0, 0.26), ("director", 0.4, 0.225)):
            self.assertEqual(
                [p.xyz().tolist() for p in wires[name].points], [[x, 0, -half], [x, 0, half]]
            )
        wires, source = dipole(0.6)
        self.assertEqual(wires["upper"].points[1].z, 0.3)
        self.assertEqual(source.plus.z - source.minus.z, 0.50 / 21)

    def test_routed_doublet(self):
        wires, source = doublet()
        self.assertEqual(validate(wires, source).item(), 0.001)
        self.assertEqual(tuple(wires), ("line_a", "line_b", "left", "right"))
        for line, arm, terminal, sign in (
            ("line_a", "left", source.minus, -1),
            ("line_b", "right", source.plus, 1),
        ):
            y = sign * 0.05
            points = wires[line].points
            self.assertIs(points[0], terminal)
            self.assertIs(points[-1], wires[arm].points[0])
            self.assertEqual(
                [p.xyz().tolist() for p in points], [[3, y, 2], [3, y, 11], [0, y, 15]]
            )
            self.assertEqual(wires[arm].points[1].xyz().tolist(), [sign * 10, y, 15])

    def test_design_parameters(self):
        p = torch.tensor([0.52, 0.45, 0.2, 10.0, 3.0, 0.5], requires_grad=True)
        elements, source = yagi(*p[:3])
        routes, _ = doublet(*p[3:5])
        vertical, _ = dipole(p[5])
        value = (
            elements["director"].points[1].xyz().sum()
            - elements["reflector"].points[0].xyz()[2]
            + source.minus.xyz()[0]
            + routes["right"].points[1].xyz()[0]
            - routes["left"].points[1].xyz()[0]
            + routes["line_a"].points[1].xyz()[0]
            + routes["line_b"].points[1].xyz()[0]
            + vertical["upper"].points[1].xyz()[2]
        )
        self.assertEqual(torch.autograd.grad(value, p)[0].tolist(), [0.5, 0.5, 3, 2, 2, 0.5])
        for factory, arg in ((dipole, 0.01), (doublet, -1), (yagi, 0)):
            with self.assertRaises(ValueError):
                factory(arg)
