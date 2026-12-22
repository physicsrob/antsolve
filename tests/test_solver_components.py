"""A physical series load keeps its terminals as cuts, solver and environment change."""

import re
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import torch

from experiments.design.antennas import dipole
from antsolve import NEC2, Galerkin
from antsolve.design import Point, Soil, Voltage, mesh_for, wire
from antsolve.design.diagnostics import mesh_change, power_balance, surface_ring
from antsolve.design.physical import PerfectGround, SeriesLoad

MODELS = Path(__file__).resolve().parents[1] / "benchmarks/models"
SOIL = Soil(13, 0.005)
F = 7_150_000
LOOK = dict(azimuth_deg=[0, 60], elevation_deg=[[10], [35]])


def _horizontal(height=4.0):
    # The physical terminals match the ends of segments 21 and 25 in the
    # horizontal reference deck. Tap points do not add another conductor.
    def p(boundary):
        return Point(20 * (boundary / 41 - 0.5), 0, height)

    a, b = p(20), p(21)
    c, d = p(24), p(25)
    wires = {
        "left": wire(p(0), a, radius=0.001),
        "right": wire(b, c, d, p(41), radius=0.001),
    }
    source = Voltage(a, b, peak_v=0.7 - 0.3j)
    loads = (SeriesLoad(a, b, 4.0, capacitance_f=1.8e-9), SeriesLoad(d, c, 12, inductance_h=5e-9))
    return wires, source, loads


def _mesh(wires, source):
    return mesh_for(wires, source, counts={"left": (20,), "right": (3, 1, 16)})


def _deck(ground):
    path = "horizontal_g1.nec" if isinstance(ground, PerfectGround) else "horizontal_g0.nec"
    deck = (MODELS / path).read_text().split("FR ")[0]
    if ground is None:
        deck = deck.split("GE ")[0] + "GE 0\n"
    return deck + """LD 0 1 21 21 4 0 1.8e-9
LD 0 1 25 25 12 5e-9
FR 0 1 0 0 7.15
EX 0 1 21 0 .7 -.3
RP 0 5 6 0 0 10 20 60
EN
"""


class PhysicalComponents(unittest.TestCase):
    def test_loading_examples(self):
        guide = MODELS.parents[1] / "experiments/solvers/loading.md"
        blocks = re.findall(r"```python\n(.*?)\n```", guide.read_text(), re.DOTALL)
        self.assertEqual(len(blocks), 2)
        with patch("builtins.print") as output:
            for code in blocks:
                exec(compile(code, str(guide), "exec"), {})
        self.assertEqual(output.call_count, 6)
        for row in output.call_args_list[:4]:
            self.assertAlmostEqual(row.args[2], 12 + 9.418258j, delta=1e-6)
        for row in output.call_args_list[4:]:
            _, impedance, loss, residual = row.args
            self.assertAlmostEqual(loss, 6 / abs(impedance) ** 2, delta=1e-12)
            self.assertTrue(np.isfinite(residual))

    def test_same_loads_and_ground_through_both_entry_points(self):
        wires, source, loads = _horizontal()
        mesh = _mesh(wires, source)
        order = [*range(20), 40, *range(20, 40)]
        for solver in (NEC2(), Galerkin()):
            for ground in (None, PerfectGround(), SOIL):
                for k in (1, 2):
                    with self.subTest(solver=solver.name, ground=ground, cuts=k):
                        opts = dict(subdivisions=k, frequency_hz=F, mesh=mesh, ground=ground)
                        s = solver.solve(wires, source, loads=loads, **opts)
                        (r,) = solver.simulate(_deck(ground), subdivisions=k).results
                        self.assertEqual(s.ground, ground)
                        self.assertTrue(s.has_loads)
                        self.assertGreater(s.load_loss_w.item(), 0)
                        for x, y in (
                            (s.load_loss_w, r.solution.loss),
                            (s.accepted_power_w, r.solution.accepted),
                            (s.impedance_ohm, r.impedances[0]),
                            (s.segment_currents_a[order], r.solution.currents),
                        ):
                            np.testing.assert_allclose(x, y, rtol=2e-8, atol=1e-12)
                        (grid,) = r.observations
                        directions = dict(
                            azimuth_deg=grid.points[:, 1], elevation_deg=90 - grid.points[:, 0]
                        )
                        np.testing.assert_allclose(
                            np.column_stack(s.far_field(**directions)),
                            grid.values,
                            rtol=2e-8,
                            atol=1e-10,
                        )
                        if ground is SOIL:
                            with self.assertRaisesRegex(ValueError, "free space"):
                                power_balance(s)
                        else:
                            balance = power_balance(s)
                            torch.testing.assert_close(balance.load_loss_w, s.load_loss_w)
                            torch.testing.assert_close(
                                balance.residual_w,
                                balance.far_w + s.load_loss_w - s.accepted_power_w,
                            )
                            self.assertLess(abs(balance.quadrature_change_w.item()), 1e-10)
                            if isinstance(solver, Galerkin):
                                self.assertLess(
                                    abs(balance.residual_w / s.accepted_power_w).item(), 1e-4
                                )

    def test_load_port_selection_and_snapshot(self):
        h = torch.tensor(4.0, dtype=torch.float64)
        wires, source, loads = _horizontal(h)
        mesh = _mesh(wires, source)
        for solver in (NEC2(), Galerkin()):
            with self.subTest(solver=solver.name):
                h.fill_(4.0)
                s = solver.solve(wires, source, mesh=mesh, frequency_hz=[F], loads=iter(loads))
                h.fill_(4.6)
                self.assertIs(s.loads[0].a, s.source.minus)
                self.assertIs(s.loads[1].a, s.wires["right"].points[2])
                self.assertEqual(s.loads[1].a.z, 4.0)
                s.load_loss_w.fill_(0)
                self.assertGreater(s.load_loss_w.item(), 0)
                # Swapping a load's endpoints or declaration order does not change the circuit.
                reversed_loads = tuple(replace(x, a=x.b, b=x.a) for x in reversed(s.loads))
                t = solver.solve(
                    s.wires, s.source, mesh=mesh, frequency_hz=[F], loads=reversed_loads
                )
                diff = mesh_change(t, s, **LOOK)
                torch.testing.assert_close(diff.delta_load_loss_w, torch.zeros_like(s.load_loss_w))
                torch.testing.assert_close(t.impedance_ohm, s.impedance_ohm)
                altered = solver.solve(
                    s.wires,
                    s.source,
                    mesh=mesh,
                    frequency_hz=[F],
                    loads=(s.loads[0], replace(s.loads[1], resistance_ohm=11)),
                )
                with self.assertRaisesRegex(ValueError, "loads"):
                    mesh_change(s, altered, **LOOK)
                one = solver.solve(s.wires, s.source, mesh=mesh, frequency_hz=F, loads=s.loads)
                with self.assertRaisesRegex(ValueError, "unloaded leg"):
                    surface_ring(one, wire="right", leg=1, position_m=0.2)

    def test_one_resistor_across_unequal_internal_cuts(self):
        wires, source = dipole()
        mesh = mesh_for(wires, source, counts=dict(lower=(10,), upper=(10,)), drive_parts=3)
        parts = (1,) * 20 + (1, 3, 2)
        load = SeriesLoad(source.minus, source.plus, resistance_ohm=31)
        for solver in (NEC2(), Galerkin()):
            opts = dict(mesh=mesh, subdivisions=parts, frequency_hz=[299792458, 315e6])
            a = solver.solve(wires, source, **opts)
            b = solver.solve(wires, source, loads=(load,), **opts)
            torch.testing.assert_close(b.impedance_ohm, a.impedance_ohm + 31, rtol=1e-9, atol=1e-9)
            torch.testing.assert_close(b.load_loss_w, 15.5 * b.feed_current_a.abs().square())
            self.assertGreater(
                (b.feed_current_a - b.segment_currents_a[..., -3:].mean(-1)).abs().max().item(),
                1e-6,
            )

    def test_live_height_and_frequency_with_fixed_load_terminals(self):
        wires, source, _ = _horizontal()
        mesh = _mesh(wires, source)
        for solver in (NEC2(), Galerkin()):
            for ground in (PerfectGround(), SOIL):

                def score(x):
                    w, v, z = _horizontal(x[0])
                    station = solver.solve(
                        w, v, mesh=mesh, frequency_hz=x[1] * 1e6, ground=ground, loads=z
                    )
                    return (
                        station.impedance_ohm.real / 100
                        + station.load_loss_w * 20
                        + station.gain(azimuth_deg=70, elevation_deg=35)
                    )

                with self.subTest(solver=solver.name, ground=ground):
                    x = torch.tensor([4.0, 7.15], dtype=torch.float64, requires_grad=True)
                    (gradient,) = torch.autograd.grad(score(x), x)
                    with torch.no_grad():
                        h = 1e-5
                        fd = torch.stack(
                            [
                                (score(x + row * h) - score(x - row * h)) / (2 * h)
                                for row in torch.eye(2, dtype=x.dtype)
                            ]
                        )
                    torch.testing.assert_close(gradient, fd, rtol=2e-5, atol=1e-7)
                    self.assertTrue((gradient.abs() > 1e-5).all())

    def test_load_validation_uses_physical_joints(self):
        wires, source, loads = _horizontal()
        a, b = source.minus, source.plus
        for bad in (True, -1, np.inf, np.nan, 2j):
            with self.subTest(value=bad), self.assertRaises(ValueError):
                SeriesLoad(a, b, resistance_ohm=bad)
        with self.assertRaises(ValueError):
            SeriesLoad(a, a, 10)
        for load in (replace(loads[0], a=replace(a)), SeriesLoad(b, loads[1].a, 1), 1):
            with (
                self.subTest(load=load),
                self.assertRaisesRegex(ValueError, "SeriesLoad|both Points"),
            ):
                Galerkin().solve(wires, source, frequency_hz=F, loads=[load])
