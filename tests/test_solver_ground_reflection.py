"""Check the GN 0 approximation with independent spatial quadrature and image limits."""

import unittest
from dataclasses import replace

import numpy as np
import torch

from antsolve import NEC2 as Collocation
from antsolve import Galerkin, parse_program
from antsolve.kernels import NEC2, Plan
from antsolve.solvers.deck import _conditions, _wires
from antsolve.solvers.integrals import assembly
from antsolve.solvers.problem import Sampling
from tests.reference.ground import (
    ANGLES,
    MONOPOLE,
    OBLIQUE,
    SITES,
    _decks,
    _prepare,
    _Quadrature,
    wire_matrix,
)
from tests.reference.wire.control import LineControl


class Reflection(unittest.TestCase):
    def test_exchanging_transmit_and_receive_ports(self):
        # Solve for both columns of the impedance matrix with independent
        # in-phase and opposing voltages. Preserve the original port widths.
        voltage = np.array([[1, 1], [1, -1]])
        prefix = OBLIQUE.split("EX ")[0]
        drives = "".join(f"EX 0 1 3 0 1\nEX 0 2 2 0 {v}\nXQ\n" for v in voltage[1])
        soil = "GN 0 0 0 0 13 .005"
        for ground in ("GN -1", "GN 1", soil):
            text = prefix.replace(soil, ground) + drives + "EN\n"
            for solver in (Collocation(), LineControl(), Galerkin()):
                errors = []
                for parts in (1, 2, 4):
                    first, second = solver.simulate(text, subdivisions=parts).results
                    self.assertFalse(second.execution.matrix_setup)
                    current = np.column_stack(
                        [[p.current for p in r.solution.ports] for r in (first, second)]
                    )
                    z = np.linalg.solve(current.T, voltage.T).T
                    errors.append(abs(z[0, 1] - z[1, 0]) / abs((z[0, 1] + z[1, 0]) / 2))
                with self.subTest(solver=solver.name, ground=ground):
                    if type(solver) is Galerkin or (
                        isinstance(solver, LineControl) and ground != soil
                    ):
                        self.assertLess(max(errors), 1e-10)
                        continue
                    # Record the finite approximation error at the ports.
                    # Both collocation and the GN 0 center-ray rule contribute.
                    if ground == soil:
                        expected = 1.46178e-4 if isinstance(solver, LineControl) else 2.28051e-2
                        self.assertAlmostEqual(errors[0] / expected, 1.0, delta=1e-4)
                    self.assertGreater(errors[0], 0)
                    self.assertLess(errors[1], 0.3 * errors[0])
                    self.assertLess(errors[2], 0.3 * errors[1])

    def test_vertical_contact_has_one_normal_incidence_factor(self):
        # Every image ray is vertical, even at the grounded end. Use
        # the same connected trial space for all three matrix evaluations.
        deck, _ = _decks(MONOPOLE)
        pec, _ = _prepare(deck)
        soil, _ = _prepare(deck.replace("GN 1", "GN 0 0 0 0 13 .005"))
        free = Plan(replace(pec.plan.m, ground=-1, ge=0))

        def matrix(plan):
            return wire_matrix(plan, pec.geometry, pec.trial)[0].numpy()

        direct = matrix(free)
        index = np.sqrt(13 - 1j * NEC2.soil_loss * pec.geometry.wavelength.item() * 0.005)
        expected = direct + (index - 1) / (index + 1) * (matrix(pec.plan) - direct)
        np.testing.assert_allclose(matrix(soil.plan), expected, rtol=1e-9, atol=1e-10)

    def test_gn0_matrix_port_and_field_integrals(self):
        for data in (OBLIQUE, OBLIQUE.replace("13 .005", "3 0")):
            model = parse_program(data).executions[0].model
            system, response = _prepare(data)
            plan, g = system.plan, system.geometry
            free = Plan(replace(plan.m, ground=-1, ge=0), kh=None)
            trial = system.trial
            direct = wire_matrix(free, g, trial)[0].numpy()
            matrix, mean = wire_matrix(plan, g, trial)
            first = _Quadrature(g, model.soil, trial, 12)
            ref = _Quadrature(g, model.soil, trial, 20)
            delta = ref.image_matrix()
            np.testing.assert_allclose(first.image_matrix(), delta, rtol=1e-10, atol=1e-12)
            # Check both directional evaluations before their reciprocal average.
            U = trial.flatten(0, 1)
            raw = U.mH @ assembly._ground(plan, g, 12) @ U
            np.testing.assert_allclose(raw, delta, rtol=1e-8, atol=1e-10)
            delta = (delta + delta.T) / 2
            np.testing.assert_allclose(matrix.numpy() - direct, delta, rtol=1e-8, atol=1e-10)
            np.testing.assert_allclose(mean.numpy(), ref.mean, rtol=1e-10, atol=1e-12)
            section, weights = next(system.cells.weights((system.cells.voltage_on_segment(3, 1),)))
            drive = weights @ ref.mean[section]
            coeff = np.linalg.solve(direct + delta, drive.conj())
            currents = trial[:, 0].numpy() @ coeff
            np.testing.assert_allclose(
                response._abc[0] + response._abc[2], currents, rtol=1e-8, atol=1e-13
            )
            np.testing.assert_allclose(response.port_currents_a[0], drive @ coeff, rtol=1e-9)
            actual = np.column_stack(response.far_field(*torch.from_numpy(ANGLES)))
            np.testing.assert_allclose(actual, ref.far(coeff), rtol=1e-9, atol=1e-12)
            # The last point is beyond the ordinary NEC-2 cutoff. Integrated
            # projection must retain the ground and disable that approximation.
            for kind, expected in zip(("E", "H"), ref.near(coeff), strict=True):
                observed = response.near_field(SITES, kind)
                self.assertLess(
                    np.linalg.norm(observed - expected) / np.linalg.norm(expected), 1e-6
                )
                np.testing.assert_allclose(observed[-1], expected[-1], rtol=1e-4, atol=1e-9)
            self.assertIsNone(plan.kh)
            with self.assertRaisesRegex(ValueError, "below ground"):
                response.near_field(np.array([[0, 0, -0.01]]), "E")

    def test_high_conductivity_limit_away_from_grazing(self):
        def measurements(ground):
            _, response = _prepare(OBLIQUE.replace("GN 0 0 0 0 13 .005", ground))
            return [
                response.port_currents_a.numpy(),
                response.segment_currents_a.numpy(),
                np.column_stack(response.far_field(*torch.from_numpy(ANGLES))),
                response.near_field(SITES, "E"),
                response.near_field(SITES, "H"),
            ]

        pec = measurements("GN 1")
        coarse = measurements("GN 0 0 0 0 13 1e6")
        fine = measurements("GN 0 0 0 0 13 1e14")
        for a, b, c in zip(coarse, fine, pec, strict=True):
            self.assertLess(np.linalg.norm(b - c) / np.linalg.norm(c), 1e-6)
            self.assertLess(np.linalg.norm(b - c), 1e-3 * np.linalg.norm(a - c))

    def test_height_and_frequency_derivatives_on_fixed_cuts(self):
        for data in (OBLIQUE, OBLIQUE.replace("GN 0 0 0 0 13 .005", "GN 1")):
            event = parse_program(data).executions[0]
            wires = _wires(event.model)
            cuts = Sampling.from_counts((5, 3), 1)
            feed = cuts.voltage_on_segment(3, 1)

            def measure(x):
                shift = x.new_tensor([0, 0, 1]) * x[0]
                body = replace(wires, points_m=tuple(p + shift for p in wires.points_m))
                trial = Galerkin().prepare(
                    body,
                    cuts,
                    x[1] * 1e6,
                    conditions=_conditions(event, cuts, grids={}, dialect="free"),
                )
                response = trial.excite((feed,))
                et, ep = response.far_field(*torch.from_numpy(ANGLES))
                z = 1 / response.port_currents_a[0]
                return torch.stack((z.real, z.imag, et.real.sum(), ep.imag.sum()))

            start = torch.tensor([0.0, 287.3], dtype=torch.float64, requires_grad=True)
            self.assertTrue(
                torch.autograd.gradcheck(measure, start, eps=1e-5, atol=2e-5, rtol=1e-4)
            )
