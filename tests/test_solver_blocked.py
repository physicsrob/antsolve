"""Force small assembly tiles so ordinary antennas straddle their boundaries."""

from dataclasses import replace
import unittest
from unittest.mock import patch

import torch

from necneo import Modern, PlaneWave, parse_program
from necneo.design import PerfectGround
from necneo.solvers.integrals import blocked
from necneo.solvers.problem import Conditions, Sampling, Wires

# A four-way joint, mixed orientations, single-interval legs, two radii,
# and a vertical that can terminate on the image plane.
GEOMETRY = """CE
GW 1 3 0 0 0 0 0 .3 .001
GW 2 5 0 0 .55 0 0 .3 .001
GW 3 1 0 0 .3 .1 0 .3 .001
GW 4 1 -.1 0 .3 0 0 .3 .001
GW 5 3 .12 .02 .2 .12 .02 .5 .0015
GE
FR 0 1 0 0 240
EX 0 1 2 0 1
XQ
EN
"""


class BlockedProjection(unittest.TestCase):
    def setUp(self):
        m = parse_program(GEOMETRY).executions[0].model
        self.wires = Wires.from_model(m)
        self.sampling = Sampling.from_counts(tuple(w.n for w in m.wires), 1)
        self.ports = tuple(self.sampling.voltage_on_segment(i, 1) for i in (2, 12))

    def build(self, limit, *, conditions=Conditions(), wires=None):
        with patch.object(blocked, "_MIN_SIZE", limit), patch.object(blocked, "_TILE", 9):
            return Modern().prepare(
                wires or self.wires, self.sampling, 240e6, conditions=conditions, retain=True
            )

    def compare(self, a, b):
        torch.testing.assert_close(
            a.segment_currents_a, b.segment_currents_a, rtol=1e-10, atol=1e-12
        )
        torch.testing.assert_close(
            a.line_charge_c_per_m, b.line_charge_c_per_m, rtol=1e-9, atol=1e-18
        )
        angles = torch.tensor([0.2, 0.6, 1.5], dtype=torch.float64)
        torch.testing.assert_close(
            a.far_field(angles, angles), b.far_field(angles, angles), rtol=1e-10, atol=1e-12
        )

    def test_operator_ports_and_incidence(self):
        wave = PlaneWave(1, 35, 21, 42, 0)
        for c in (
            Conditions(),
            Conditions(ground=PerfectGround(), plane_connections=True, extended_kernel=True),
        ):
            with self.subTest(ground=c.ground):
                full = self.build(999, conditions=c)
                grid = self.build(1, conditions=c)
                self.assertTrue(grid.trial.is_sparse and grid.mean.is_sparse)
                torch.testing.assert_close(grid.trial.to_dense(), full.trial.flatten(0, 1))
                torch.testing.assert_close(grid.mean.to_dense(), full.mean)
                torch.testing.assert_close(grid.matrix, full.matrix, rtol=2e-12, atol=1e-10)
                self.compare(grid.excite(self.ports[:1]), full.excite(self.ports[:1]))
                a, b = grid.multiport(self.ports), full.multiport(self.ports)
                torch.testing.assert_close(a.admittance_s, b.admittance_s, rtol=1e-10, atol=1e-12)
                volts = torch.tensor([1, 0.4j], dtype=torch.complex128)
                self.compare(a.excite(volts), b.excite(volts))
                self.compare(grid.illuminate(wave), full.illuminate(wave))

    def test_restored_drive_uses_the_same_sparse_maps(self):
        original = Modern().simulate(GEOMETRY).results[0]
        restart = GEOMETRY.replace("EX 0", "WG\nNX\nCE Reuse\nGF\nGE\nEX 0")
        with (
            patch.object(blocked, "_MIN_SIZE", 1),
            patch.object(blocked, "_TILE", 8),
            patch.object(blocked, "basis", wraps=blocked.basis) as make,
        ):
            run = Modern().simulate(restart)
        self.assertEqual(make.call_count, 2)
        self.assertAlmostEqual(original.impedances[0], run.results[0].impedances[0], places=9)

    def test_keep_corrections_and_derivatives(self):
        radii = self.wires.radii_m
        step = replace(self.wires, radii_m=(radii[0] / 2, *radii[1:]))
        self.assertFalse(self.build(1, wires=step).trial.is_sparse)
        self.assertFalse(
            self.build(1, conditions=Conditions(cutoff_wavelengths=1.0)).trial.is_sparse
        )
        radius = radii[0].clone().requires_grad_()
        live = replace(self.wires, radii_m=(radius, *radii[1:]))
        full = self.build(1, wires=live)
        self.assertFalse(full.trial.is_sparse)
        current = full.excite(self.ports[:1]).port_currents_a
        self.assertTrue(torch.autograd.grad(current.real.sum(), radius)[0].isfinite())
