"""Reciprocal transmission and reception, wave order and voltage reuse."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import Galerkin
from antsolve.kernels import NEC2
from antsolve.solvers.deck import _wires
from antsolve.solvers.problem import Sampling
from tests.test_incident import PUBLIC, WIRE

TILTED = "CE\nGW 1 9 -.16 .04 .08 .2 .11 .44 .001\nGE\nFR 0 1 0 0 247.3\n"


class PlaneWave(unittest.TestCase):
    def test_reciprocity_of_transmit_and_receive_includes_phase_and_handedness(self):
        # A 1 V source and a unit plane wave use conjugate *physical* observables.
        # Reciprocity is bilinear for complex phasors. Do not conjugate the wave.
        m = antsolve.parse_program(TILTED + "EX 0 1 3 0 1\nXQ\nEN\n").executions[0].model
        for cuts in (1, (1, 2, 3, 1, 2, 1, 1, 1, 1)):
            sampling = Sampling.from_counts((9,), cuts)
            system = Galerkin().prepare(_wires(m), sampling, m.f * 1e6)
            feed = sampling.voltage_on_segment(3, 1)
            tx = system.excite((feed,))
            theta, phi, eta = (
                torch.tensor([53.0, 81.0, 23.0], dtype=torch.float64) * NEC2.radians_per_degree
            )
            et, ep = tx.far_field(theta[None], phi[None])
            first = et * eta.cos() + ep * eta.sin()
            second = et * eta.sin() - ep * eta.cos()
            for k, mix in enumerate((0j, -0.7j, 0.7j), 1):
                wave = antsolve.PlaneWave(k, 53, 81, 23, 0.7)
                rx = system.illuminate(wave)
                a, _, c = rx._abc
                g = system.geometry
                center_mean = a + c * torch.sinc(NEC2.two_pi * g.length / (2 * np.pi))
                section, weights = next(system.cells.weights((feed,)))
                current = center_mean[section] @ center_mean.new_tensor(weights)
                transmit = first + mix * second
                reference = 1j * 4 * np.pi * g.wavelength * transmit / (NEC2.eta * NEC2.two_pi)
                with self.subTest(cuts=cuts, kind=k):
                    self.assertGreater(abs(reference.item()), 1e-5)
                    torch.testing.assert_close(current, reference[0], rtol=1e-7, atol=1e-12)
                    self.assertEqual(rx.port_currents_a.numel(), 0)

    def test_handbook_receiving_examples_over_ground(self):
        data = (PUBLIC / "guide07-08.nec").read_bytes()
        installed = antsolve.compat.simulate(data)
        with patch("antsolve.backend.execute", side_effect=AssertionError):
            historical = _SharedNEC2().simulate(data)
            other = Galerkin().simulate(data)
        self.assertEqual(_untimed(historical.listing), _untimed(installed.listing))
        self.assertEqual([r.execution.model.ground for r in other.results], [-1, -1, 1, 0, -1, -1])
        for r, ref in zip(other.results, installed.results, strict=True):
            self.assertIsNone(r.solution.accepted)
            self.assertIsNone(r.solution.radiated)
            self.assertFalse(r.impedances)
            self.assertEqual(len(r.observations), len(ref.observations))
            self.assertTrue(np.isfinite(r.solution.currents).all())
            self.assertGreater(np.linalg.norm(r.solution.currents), 1e-5)
            np.testing.assert_array_equal(r.observations[0].points, ref.observations[0].points)
        self.assertNotIn("POWER BUDGET", other.listing)

    def test_wave_sweep_order_polarization_and_reuse(self):
        data = (
            TILTED.replace("FR 0 1 0 0 247.3", "FR 0 2 0 0 200 10")
            + "EX 3 2 2 0 10 30 20 5 10 .5\nRP 0 1 1 0 30\nEN\n"
        )
        for method in (_SharedNEC2(), Galerkin()):
            with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as lu:
                output = method.simulate(data, subdivisions=2)
            self.assertEqual(lu.call_count, 2)
            self.assertEqual(
                [
                    (r.frequency_mhz, r.execution.incident.theta, r.execution.incident.phi)
                    for r in output.results
                ],
                [(f, t, p) for f in (200, 210) for p in (30, 40) for t in (10, 15)],
            )
            self.assertTrue(
                all(np.isfinite(r.observations[0].pattern.total_db).all() for r in output.results)
            )
            run = method.simulate(
                WIRE
                + "LD 0 1 4 4 10\nEX 0 1 4\nXQ\nEX 3 1 1 0 60 0 0 0 0 .25\nXQ\nEX 0 1 4\nXQ\nEN\n"
            )
            a, b, c = run.results
            self.assertEqual(a.impedances, c.impedances)
            self.assertFalse(b.impedances)
            self.assertEqual(b.solution.ports, ())
            self.assertGreater(b.solution.loss, 0)
            self.assertEqual(b.solution.factor_seconds, 0)
            self.assertEqual(c.solution.factor_seconds, 0)
