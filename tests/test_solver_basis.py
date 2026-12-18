"""Prove that the reporting contract does not prescribe the number of unknowns."""

from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility.reports import read_report
from experiments.design.antennas import dipole
from experiments.galerkin import observe, rooftop
from experiments.solvers import Galerkin
from experiments.solvers.kernels import _wire_plan
from necneo import Unsupported
from necneo.design import mesh_for
from necneo.kernels import Plan

HALF = Path(__file__).resolve().parents[1] / "benchmarks/models/half.nec"


class BasisIndependence(unittest.TestCase):
    def _prepare(self, wires, sampling, frequency, *, conditions=None, reuse=None, retain=False):
        # A test fixture only. Use the existing piecewise-linear reference on
        # the input intervals. It has no NEC sinusoidal coefficients.
        self.assertIsNone(reuse)
        self.assertFalse(retain)
        p, g = _wire_plan(wires, sampling, frequency)
        self.assertEqual(p.n, 21)
        self.assertEqual(p.feeds, [])

        def excite(sources):
            (port,) = sources
            ((support, weights),) = sampling.weights(sources)
            self.assertEqual(weights, [1.0])
            model = replace(p.m, sources=((0, support.start + 1, port.peak_v),))
            trial = rooftop.solve(Plan(model), g)
            self.assertEqual(tuple(trial.matrix.shape), (20, 20))
            slope = (trial.endpoints[:, 1] - trial.endpoints[:, 0]) / (g.length * g.wavelength)

            def field(t, phi):
                return observe.field(g, t, phi, endpoints=trial.endpoints).unbind(-1)

            return SimpleNamespace(
                port_currents_a=trial.mean[support],
                segment_currents_a=trial.mean,
                line_charge_c_per_m=1j * slope / (2 * torch.pi * frequency),
                loss_w=g.length.new_zeros(()),
                multiply_loaded=False,
                far_field=field,
            )

        return SimpleNamespace(fill_seconds=0.0, factor_seconds=0.0, excite=excite)

    def test_different_basis_both_entry_points(self):
        args = dipole()
        mesh = mesh_for(*args, counts={"lower": (10,), "upper": (10,)})
        with patch.object(Galerkin, "prepare", side_effect=self._prepare):
            run = Galerkin().simulate(HALF.read_bytes())
            design = Galerkin().solve(*args, frequency_hz=299_792_458, mesh=mesh)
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

    def test_internal_values_cannot_leak_or_broadcast_into_reports(self):
        def prepare_with_fault(*args, **kwargs):
            system = self._prepare(*args, **kwargs)

            def excite(sources):
                response = system.excite(sources)
                if fault == "wire currents":
                    response.segment_currents_a = response.segment_currents_a[:-1]
                elif fault == "load power":
                    response.loss_w = torch.zeros(1, dtype=torch.float64)
                elif fault == "load overlap":
                    response.multiply_loaded = 1
                else:
                    response.far_field = lambda t, p: (torch.zeros(1, dtype=torch.complex128),) * 2
                return response

            return SimpleNamespace(fill_seconds=0.0, factor_seconds=0.0, excite=excite)

        for fault in ("wire currents", "field per direction", "load power", "load overlap"):
            with (
                self.subTest(fault=fault),
                patch.object(Galerkin, "prepare", side_effect=prepare_with_fault),
            ):
                with self.assertRaisesRegex(Unsupported, fault):
                    Galerkin().simulate(HALF.read_bytes())
