"""The same physical model, fixed cuts, measurements and optimization with either solver."""

import re
import unittest
import warnings
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from experiments.design.antennas import dipole, yagi
from antsolve import NEC2, Galerkin
from antsolve.design import Point, Voltage, mesh_for, wire
from antsolve.kernels import NEC2 as profile
from antsolve.solvers import sinusoidal

ROOT = Path(__file__).resolve().parents[1]
F0 = 299_792_458
METHODS = (NEC2(), Galerkin())


def _doublet():
    a, b = Point(0, -0.025, 1), Point(0, 0.025, 1)
    left, right = Point(0, -0.025, 15), Point(0, 0.025, 15)
    wires = {
        "left": wire(left, Point(-10, -0.025, 15), radius=0.001),
        "right": wire(right, Point(10, 0.025, 15), radius=0.001),
        "line_a": wire(a, left, radius=0.001),
        "line_b": wire(b, right, radius=0.001),
    }
    return wires, Voltage(a, b)


def _examples():
    counts = {"lower": (10,), "upper": (10,)}
    yield ROOT / "benchmarks/models/half.nec", dipole(), counts, [*range(10), -1, *range(10, 20)]
    yield ROOT / "benchmarks/models/yagi.nec", yagi(), dict(
        counts, reflector=(21,), director=(21,)
    ), [*range(31), -1, *range(31, 62)]
    yield ROOT / "compatibility/validation/evidence/doublet.nec", _doublet(), {
        "left": (5,),
        "right": (5,),
        "line_a": (7,),
        "line_b": (7,),
    }, list(range(25))


class DesignMeasurements(unittest.TestCase):
    def test_moving_a_corner_preserves_the_fixed_numerical_layout(self):
        def antenna(y):
            a, b = Point(0, 0, -0.005), Point(0, 0, 0.005)
            elbow = Point(0, 0, 0.10)
            wires = {
                "left": wire(a, Point(0, 0, -0.21), radius=0.001),
                "right": wire(b, elbow, Point(0, y, 0.20), radius=0.001),
            }
            return wires, Voltage(a, b)

        def make(y):
            return mesh_for(*antenna(y), max_length_m=0.04)

        mesh = make(0.11)
        self.assertNotEqual(mesh.corner_joints, make(0.09).corner_joints)
        self.assertEqual(mesh.corner_joints, mesh.subdivide(wire_factor=2).corner_joints)

        def evaluate(y):
            z = Galerkin().solve(*antenna(y), frequency_hz=300e6, mesh=mesh).impedance_ohm
            return torch.stack((z.real, z.imag))

        # The moving joint crosses the initial selection threshold at y=.10 m.
        y = torch.tensor(0.10, dtype=torch.float64, requires_grad=True)
        slope = torch.autograd.functional.jacobian(evaluate, y)
        h = 1e-5
        fd = (evaluate(y + h) - evaluate(y - h)) / (2 * h)
        torch.testing.assert_close(slope, fd, rtol=1e-5, atol=1e-6)

    def test_shared_interface_guide(self):
        guide = ROOT / "docs/solver-interface.md"
        blocks = re.findall(r"```python\n(.*?)\n```", guide.read_text(), re.DOTALL)
        self.assertEqual(len(blocks), 2)
        scope = {}
        with patch("builtins.print") as printed:
            for code in blocks:
                exec(compile(code, str(guide), "exec"), scope)
        values = [call.args for call in printed.call_args_list]
        self.assertEqual([row[0] for row in values], ["nec2", "default"] * 2)
        self.assertEqual(scope["mesh"].segment_count, 25)
        for row, z in zip(
            values,
            [84.816 + 48.009j, 85.000 + 49.346j, 202.804 - 918.451j, 358.132 - 933.300j],
            strict=True,
        ):
            self.assertAlmostEqual(row[1], z, delta=0.001)
        for row in values[2:]:
            self.assertTrue(np.isfinite(row[2]) and row[2] != 0)

    def test_doublet_energy_check_uses_only_public_measurements(self):
        args = _doublet()
        mesh = mesh_for(*args, counts={"left": (5,), "right": (5,), "line_a": (7,), "line_b": (7,)})
        for solver in METHODS:
            expected = 1.62066916 if isinstance(solver, NEC2) else 1.000000005
            station = solver.solve(*args, mesh=mesh, frequency_hz=7.1e6)
            for order in (12, 24):
                u, weights = np.polynomial.legendre.leggauss(order)
                et, ep = station.far_field(
                    azimuth_deg=np.arange(2 * order) * 180 / order,
                    elevation_deg=np.rad2deg(np.arcsin(u))[:, None],
                )
                density = (et.abs().square() + ep.abs().square()) / (2 * profile.eta)
                far = (torch.from_numpy(weights) @ density.sum(-1)) * np.pi / order
                self.assertAlmostEqual(
                    (far / station.accepted_power_w).item(), expected, delta=1e-7
                )

    def test_same_physical_problem_through_both_routes(self):
        for path, args, counts, order in _examples():
            mesh = mesh_for(*args, counts=counts)
            for solver in METHODS:
                for k in (1, 2):
                    with self.subTest(case=path.name, solver=solver.name, parts=k):
                        (deck,) = solver.simulate(path.read_bytes(), subdivisions=k).results
                        design = solver.solve(
                            *args, mesh=mesh, frequency_hz=deck.frequency_mhz * 1e6, subdivisions=k
                        )
                        self.assertEqual(design.solver, deck.solver)
                        self.assertEqual(design.subdivisions, deck.subdivisions)
                        self.assertIs(design.mesh, mesh)
                        self.assertEqual(design.segment_currents_a.shape, (mesh.segment_count,))
                        np.testing.assert_allclose(
                            design.impedance_ohm, deck.impedances[0], rtol=1e-8
                        )
                        np.testing.assert_allclose(
                            design.accepted_power_w, deck.solution.accepted, rtol=1e-8
                        )
                        np.testing.assert_allclose(
                            design.segment_currents_a[order],
                            deck.solution.currents,
                            rtol=1e-8,
                            atol=1e-12,
                        )
                        (pattern,) = deck.observations
                        angles = dict(
                            azimuth_deg=pattern.points[:, 1],
                            elevation_deg=90 - pattern.points[:, 0],
                        )
                        values = np.column_stack(design.far_field(**angles))
                        np.testing.assert_allclose(values, pattern.values, rtol=1e-8, atol=1e-10)
                        np.testing.assert_allclose(
                            design.gain(**angles),
                            10 ** (pattern.pattern.total_db / 10),
                            rtol=1e-8,
                            atol=1e-10,
                        )

    def test_unequal_subdivision_keeps_drive_work_and_phase(self):
        # Unequal numerical resolution in three equal thirds of one physical source.
        wires, source = dipole()
        counts = {"lower": (10,), "upper": (10,)}
        drive = replace(source, peak_v=-1 + 2j)
        mesh = mesh_for(wires, drive, counts=counts, drive_parts=3)
        # Put three pieces in the middle third. One, two and three in order
        # nearly cancel the averaging error by symmetry on this dipole.
        parts = (1,) * 20 + (1, 3, 2)
        # Compare to six individually addressed deck drives on the same metal.
        z = np.array([-9, -3, -1, 1, 3, 6, 9]) / 756
        deck = "CE\nGW 1 10 0 0 -.25 0 0 %.17g .001\n" % z[0]
        for i, (a, b) in enumerate(zip(z, z[1:]), 2):
            deck += f"GW {i} 1 0 0 {a:.17g} 0 0 {b:.17g} .001\n"
        deck += f"GW 8 10 0 0 {z[-1]:.17g} 0 0 .25 .001\nGE\nFR 0 1 0 0 299.792458\n"
        weights = np.diff(z) / (z[-1] - z[0])
        for i, w in enumerate(weights, 2):
            deck += f"EX 0 {i} 1 0 {-w:.17g} {2*w:.17g}\n"
        deck += "XQ\nEN\n"
        for solver in METHODS:
            s = solver.solve(wires, drive, frequency_hz=F0, mesh=mesh, subdivisions=parts)
            r = solver.simulate(deck).results[0]
            phasors = np.array([port.current for port in r.solution.ports])
            self.assertAlmostEqual(s.feed_current_a.item(), weights @ phasors, delta=1e-10)
            self.assertAlmostEqual(s.accepted_power_w.item(), r.solution.accepted, delta=1e-10)
            self.assertGreater(abs(phasors.mean() - s.feed_current_a.item()), 1e-6)
            unit = solver.solve(wires, source, frequency_hz=F0, mesh=mesh, subdivisions=parts)
            torch.testing.assert_close(s.impedance_ohm, unit.impedance_ohm)
            torch.testing.assert_close(s.accepted_power_w, 5 * unit.accepted_power_w)

    def test_different_radii_on_equivalent_physical_and_deck_models(self):
        wires, source = dipole()
        wires["lower"] = replace(wires["lower"], radius=0.0008)
        source = replace(source, radius=0.001)
        mesh = mesh_for(wires, source, counts={"lower": (10,), "upper": (10,)})
        z = 0.25 / 21
        deck = f"""CE
GW 1 10 0 0 -.25 0 0 {-z} .0008
GW 2 10 0 0 {z} 0 0 .25 .001
GW 3 1 0 0 {-z} 0 0 {z} .001
GE
FR 0 1 0 0 299.792458
EX 0 3 1 0 1
XQ
EN
"""
        for k in (1, 2):
            options = dict(mesh=mesh, frequency_hz=F0, subdivisions=k)
            for solver in METHODS:
                design = solver.solve(wires, source, **options)
                (result,) = solver.simulate(deck, subdivisions=k).results
                self.assertAlmostEqual(
                    design.impedance_ohm.item(), result.impedances[0], delta=1e-8
                )
                uniform = solver.simulate(deck.replace(".0008", ".001"), subdivisions=k)
                self.assertGreater(
                    abs(uniform.results[0].impedances[0] - result.impedances[0]), 0.1
                )

    def test_shared_and_independent_radius_derivatives(self):
        wires, source = dipole()
        mesh = mesh_for(wires, source, counts={"lower": (6,), "upper": (6,)})
        r = torch.tensor(0.001, dtype=torch.float64, requires_grad=True)
        for solver in METHODS:

            def evaluate(radius, lower=None):
                layout = {k: replace(w, radius=radius) for k, w in wires.items()}
                if lower is not None:
                    layout["lower"] = replace(layout["lower"], radius=lower)
                return solver.solve(
                    layout, replace(source, radius=radius), mesh=mesh, frequency_hz=F0
                ).impedance_ohm.imag

            (slope,) = torch.autograd.grad(evaluate(r), r)
            h = 1e-8
            diff = (evaluate(r.detach() + h) - evaluate(r.detach() - h)) / (2 * h)
            torch.testing.assert_close(slope, diff, rtol=2e-5, atol=1e-6)
            self.assertGreater(abs(slope.item()), 0.1)
            lower = r.detach().clone().requires_grad_()
            partials = torch.autograd.grad(evaluate(r, lower), (r, lower))
            torch.testing.assert_close(sum(partials), slope)
            for value in (0.0008, 0.001):
                x = r.detach().new_tensor(value, requires_grad=True)
                (partial,) = torch.autograd.grad(evaluate(r.detach(), x), x)
                diff = (evaluate(r.detach(), value + h) - evaluate(r.detach(), value - h)) / (2 * h)
                torch.testing.assert_close(partial, diff, rtol=2e-5, atol=1e-6)
                with warnings.catch_warnings():
                    warnings.filterwarnings(
                        "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                    )
                    _, tangent = torch.func.jvp(
                        lambda leg: evaluate(r.detach(), leg),
                        (x.detach(),),
                        (torch.ones_like(x),),
                    )
                torch.testing.assert_close(partial, tangent, rtol=1e-8, atol=1e-6)
                self.assertGreater(abs(partial.item()), 0.1)

    def test_inference_mesh_search_then_autograd_and_forward_mode(self):
        # Start with a cold cache. Quadrature constants must survive a change of mode.
        mesh = mesh_for(*dipole(), max_length_m=0.05, drive_parts=2)
        for solver in METHODS:
            sinusoidal._legendre.cache_clear()
            for k in (1, 2):

                def measure(x):
                    s = solver.solve(
                        *dipole(x), mesh=mesh, frequency_hz=[F0, 301e6], subdivisions=k
                    )
                    gain = s.gain(azimuth_deg=torch.tensor([[0], [90]]), elevation_deg=[10, 30])
                    self.assertEqual(gain.shape, (2, 2, 2))
                    return gain.mean() + 1e-3 * s.impedance_ohm.real.sum()

                with self.subTest(solver=solver.name, parts=k):
                    length = torch.tensor(0.50, dtype=torch.float64)
                    with torch.inference_mode():
                        trial = measure(length)
                    live = length.clone().requires_grad_()
                    score = measure(live)
                    torch.testing.assert_close(trial, score)
                    (slope,) = torch.autograd.grad(score, live)
                    h = 1e-5
                    fd = (measure(length + h) - measure(length - h)) / (2 * h)
                    torch.testing.assert_close(slope, fd, rtol=2e-5, atol=1e-7)
                    torch.testing.assert_close(slope, torch.func.grad(measure)(length))
                    with warnings.catch_warnings():
                        warnings.filterwarnings(
                            "ignore", r"`torch\.jit\.script` is deprecated", DeprecationWarning
                        )
                        torch.testing.assert_close(slope, torch.func.jacfwd(measure)(length))
                    self.assertGreater(abs(slope.item()), 0.1)

    def test_bind_live_geometry_and_reuse_on_new_directions(self):
        for solver in METHODS:
            length = torch.tensor(0.50, dtype=torch.float64)
            s = solver.solve(*dipole(length), frequency_hz=[F0], max_length_m=0.025)
            old = s.segment_currents_a
            field = s.far_field(azimuth_deg=0, elevation_deg=20)
            self.assertEqual(field[0].shape, (1,))
            length.fill_(0.51)
            s.frequency_hz.fill_(0)
            s.feed_current_a.fill_(0)
            s.segment_currents_a.fill_(0)
            s.wires.clear()
            self.assertEqual(s.frequency_hz.item(), F0)
            self.assertGreater(abs(s.feed_current_a.item()), 0)
            self.assertEqual(s.wires["lower"].points[0].z, -0.25)
            torch.testing.assert_close(s.segment_currents_a, old)
            torch.testing.assert_close(s.far_field(azimuth_deg=0, elevation_deg=20), field)
