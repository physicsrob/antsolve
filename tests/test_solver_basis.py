"""Prove that the reporting contract does not prescribe the number of unknowns."""

import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import torch

from tests.reference.reports import read_report
from tests.fixtures.antennas import dipole
from tests.reference import rooftop
from antsolve import Unsupported, parse_program
from antsolve.compat import wire_plan
from antsolve.design import mesh_for
from antsolve.solvers import checkpoint
from antsolve.solvers.api import Solver
from antsolve.solvers.kernels import _wire_plan

HALF = Path(__file__).resolve().parents[1] / "examples/half.nec"


class _Rooftop(Solver):
    """Test fixture for a single voltage on an unloaded free-space dipole."""

    name = "rooftop"

    def prepare(self, wires, sampling, frequency, *, conditions, reuse=None, retain=False):
        if reuse or retain or conditions.loads or conditions.ground is not None:
            raise AssertionError("unexpected request for a test fixture")
        p, g, _ = _wire_plan(wires, sampling, frequency)
        if g.center[:, :2].any() or g.direction[:, :2].any() or (g.direction[:, 2] <= 0).any():
            raise AssertionError("expected a dipole along +z")
        projection, matrix = rooftop.operator(p, g)
        factors = torch.linalg.lu_factor(matrix)
        # Integrate the linear current directly on each span, in wavelengths.
        x, w = (p.alg.arr(a / 2) for a in np.polynomial.legendre.leggauss(12))
        z = (g.center[:, 2, None] + g.length[:, None] * x).flatten()
        k = p.profile.two_pi
        scale = 1j * p.profile.eta * k / (4 * torch.pi)

        def excite(sources):
            (port,) = sources
            ((support, weights),) = sampling.weights(sources)
            voltage = p.voltage.new_zeros(p.n)
            voltage[support] = port.peak_v * g.length.new_tensor(weights)
            rhs = projection.T @ (voltage.repeat_interleave(2) / 2)
            coeff = torch.linalg.lu_solve(*factors, rhs[:, None])[:, 0]
            ends = (projection @ coeff).reshape(-1, 2)
            mean = ends.mean(-1)
            change = ends[:, 1] - ends[:, 0]
            slope = change / (g.length * g.wavelength)
            current = mean[:, None] + change[:, None] * x
            weighted = (current * g.length[:, None] * w).flatten()

            def field(theta, phi):
                phase = torch.exp(1j * k * theta.cos()[..., None] * z)
                et = scale * theta.sin() * (phase @ weighted)
                return et, torch.zeros_like(et)

            return SimpleNamespace(
                port_currents_a=mean[support],
                segment_currents_a=mean,
                line_charge_c_per_m=1j * slope / (2 * torch.pi * frequency),
                loss_w=g.length.new_zeros(()),
                multiply_loaded=False,
                far_field=field,
            )

        return SimpleNamespace(fill_seconds=0.0, factor_seconds=0.0, excite=excite)


class BasisIndependence(unittest.TestCase):
    def test_different_basis_both_entry_points(self):
        args = dipole()
        mesh = mesh_for(*args, counts={"lower": (10,), "upper": (10,)})
        method = _Rooftop()
        run = method.simulate(HALF.read_bytes())
        design = method.solve(*args, frequency_hz=299_792_458, mesh=mesh)
        self.assertEqual((run.solver, design.solver), ("rooftop", "rooftop"))
        (result,) = run.results
        current_tables = [t for t in read_report(run.listing).tables if t.kind == "current"]
        self.assertEqual([len(t.rows) for t in current_tables], [21])
        self.assertAlmostEqual(result.impedances[0], 83.406917 + 45.609591j, delta=1e-6)
        self.assertAlmostEqual(result.impedances[0], design.impedance_ohm.item(), delta=1e-8)
        order = [*range(10), -1, *range(10, 20)]
        np.testing.assert_allclose(
            design.segment_currents_a[order], result.solution.currents, rtol=1e-9
        )
        (obs,) = result.observations
        fields = design.far_field(azimuth_deg=obs.points[:, 1], elevation_deg=90 - obs.points[:, 0])
        np.testing.assert_allclose(np.column_stack(fields), obs.values, rtol=1e-9, atol=1e-12)

    def test_one_factorization_for_multiple_drives_and_observations(self):
        program = parse_program(HALF.read_text().replace("RP 0", "XQ\nEX 0 1 7 0 .6 -.8\nXQ\nRP 0"))
        with patch.object(torch.linalg, "lu_factor", wraps=torch.linalg.lu_factor) as factor:
            center, offset, pattern = _Rooftop().execute(program)
            self.assertEqual(factor.call_count, 1)
            self.assertEqual(factor.call_args.args[0].shape, (20, 20))
        self.assertIs(pattern.solution, offset.solution)
        for index, result in enumerate((center, offset)):
            plan = wire_plan(program, index=index)
            direct = rooftop.solve(plan, plan.geometry())
            self.assertEqual(len(result.solution.currents), 21)
            np.testing.assert_allclose(result.solution.currents, direct.mean, rtol=1e-10)

    def test_saving_requires_a_known_basis_before_preparation(self):
        deck = HALF.read_text().replace("EN\n", "WG\nEN\n")
        with patch.object(_Rooftop, "prepare", side_effect=AssertionError):
            with self.assertRaisesRegex(Unsupported, "no saved factor format for rooftop"):
                _Rooftop().simulate(deck)

    def test_internal_values_cannot_leak_or_broadcast_into_reports(self):
        def prepare_with_fault(*args, **kwargs):
            system = original(*args, **kwargs)
            self.assertNotIsInstance(system, checkpoint.Savable)

            def excite(sources):
                response = system.excite(sources)
                if fault == "wire currents":
                    response.segment_currents_a = response.segment_currents_a[:-1]
                elif fault == "line charge":
                    response.line_charge_c_per_m = None
                elif fault == "field polarizations":
                    response.far_field = lambda t, p: (t,)
                elif fault == "load power":
                    response.loss_w = torch.zeros(1, dtype=torch.float64)
                elif fault == "load overlap":
                    response.multiply_loaded = 1
                else:
                    response.far_field = lambda t, p: (torch.zeros(1, dtype=torch.complex128),) * 2
                return response

            return SimpleNamespace(fill_seconds=0.0, factor_seconds=0.0, excite=excite)

        original = _Rooftop().prepare
        for fault in (
            "wire currents",
            "line charge",
            "field per direction",
            "field polarizations",
            "load power",
            "load overlap",
        ):
            with (
                self.subTest(fault=fault),
                patch.object(_Rooftop, "prepare", side_effect=prepare_with_fault),
            ):
                with self.assertRaisesRegex(Unsupported, fault):
                    _Rooftop().simulate(HALF.read_bytes())
