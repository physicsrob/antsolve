"""Both wire solvers retain GN 2 tables and the chosen NH convention."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

import antsolve
from compatibility.contracts.probes import record
from experiments.solvers.replay import _SharedNEC2, _untimed
from antsolve import NEC2, Galerkin
from antsolve.kernels import Plan, somnec
from tests.test_solver_ground import _prepare
from tests.test_solver_ground_reflection import ANGLES, _Quadrature


def _deck(fixed, *, split=1):
    lines = [
        f"GW 1 {7*split} -.25 0 .24 .25 0 .24 .001",
        "GE 1",
        "GN 2 0 0 0 13 .005",
        "FR 0 1 0 0 299.8",
    ]
    for i in range(split):
        lines.append(f"EX 0 1 {3*split+i+1} 0 {1/split:g}")
    lines += [
        "NE 0 2 1 1 .15 .10 .12 .1 0 0",
        "NH 0 2 1 1 .15 .10 .12 .1 0 0",
        "RP 0 3 2 0 0 0 30 120",
    ]
    rows = [record(line, fixed) for line in lines]
    if fixed:
        # The 1981 geometry tag is three columns wide.
        rows[:2] = [row[:2] + row[3:] for row in rows[:2]]
    return "CE\n" + "\n".join(rows) + "\nEN\n"


class SharedSommerfeld(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.table = somnec.generate(13, 0.005, 299.8)

    def test_electric_and_magnetic_projections_at_supplied_and_finer_cuts(self):
        magnetic = []
        for fixed in (False, True):
            options = dict(ground_table=self.table, dialect="fixed-bz" if fixed else "free")
            with patch.object(
                somnec, "generate", side_effect=AssertionError("unexpected table regeneration")
            ):
                for k in (1, 2):
                    with self.subTest(profile=options["dialect"], parts=k):
                        reference = antsolve.compat.simulate(_deck(fixed, split=k), **options)
                        solve = _SharedNEC2() if k == 1 else NEC2()
                        run = solve.simulate(_deck(fixed), subdivisions=k, **options)
                        self.assertEqual(len(run.results), 3)
                        if k == 1:
                            self.assertEqual(_untimed(run.listing), _untimed(reference.listing))
                            magnetic.append(run.results[1].observations[0].values)
                        expected = np.mean([p.current for p in reference.results[0].solution.ports])
                        (actual,) = run.results[0].solution.ports
                        self.assertAlmostEqual(actual.current, expected, delta=1e-10)
                        for a, b in zip(run.results, reference.results, strict=True):
                            np.testing.assert_allclose(
                                a.observations[0].values,
                                b.observations[0].values,
                                rtol=1e-9,
                                atol=1e-12,
                            )
        self.assertGreater(np.max(abs(magnetic[1] - magnetic[0])), 1e-8)

    def test_preflight_before_the_first_action(self):
        text = _deck(False)
        changed = text.replace("13. .005", "9. .005")
        self.assertNotEqual(text, changed)
        sequence = text.replace("EN\n", "NX\n") + changed
        for solver in (_SharedNEC2(), Galerkin()):
            with patch.object(type(solver), "prepare", side_effect=AssertionError):
                with self.assertRaisesRegex(antsolve.Unsupported, "matching SOMNEC table"):
                    solver.simulate(sequence, ground_table=self.table)

    def test_integrated_solution_follows_the_dialect_for_nh(self):
        with (
            patch.object(Plan, "assemble", side_effect=AssertionError("used collocation")),
            patch.object(somnec, "generate", side_effect=AssertionError("replaced grid")),
        ):
            system, response = _prepare(_deck(False), table=self.table)
            runs = [
                Galerkin().simulate(_deck(fixed), dialect=dialect, ground_table=self.table)
                for fixed, dialect in ((False, "free"), (True, "fixed-bz"))
            ]
        free, fixed = ([step.observations[0] for step in run.results] for run in runs)
        for idx in (0, 2):
            np.testing.assert_allclose(free[idx].values, fixed[idx].values, rtol=1e-10, atol=1e-12)
        self.assertGreater(np.max(abs(free[1].values - fixed[1].values)), 1e-8)
        sites = free[1].points
        wave = system.geometry.wavelength.item()
        # NEC2DX takes a centered curl of six offset electric readings.
        gradients = []
        for step in np.eye(3) * (0.001 * wave):
            plus = response.near_field(sites + step, "E")
            minus = response.near_field(sites - step, "E")
            gradients.append((plus - minus) / 0.002)
        dx, dy, dz = gradients
        curl = np.column_stack((dy[:, 2] - dz[:, 1], dz[:, 0] - dx[:, 2], dx[:, 1] - dy[:, 0]))
        np.testing.assert_allclose(free[1].values, 4.2246e-4j * curl, rtol=1e-8, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "stencil"):
            response.near_field(np.array([[0.1, 0.1, 0.0001]]), "H")

        # The 1981 rule directly reflects H even for GN 2. Reconstruct the
        # complete current from physical center samples for spatial integration.
        ref = _Quadrature(system.geometry, system.plan.soil, system.trial, 20)
        coeff = np.linalg.solve(
            system.trial[:, 0].numpy(), (response._abc[0] + response._abc[2]).numpy()
        )
        expected = ref.near(coeff, sites)[1]
        np.testing.assert_allclose(fixed[1].values, expected, rtol=1e-5, atol=1e-10)
        far = np.column_stack(response.far_field(*torch.from_numpy(ANGLES)))
        np.testing.assert_allclose(far, ref.far(coeff), rtol=1e-9, atol=1e-12)

    def test_integrated_subdivision_matches_explicit_half_volt_sources(self):
        opts = dict(ground_table=self.table)
        actual = Galerkin().simulate(_deck(False), subdivisions=2, **opts)
        explicit = Galerkin().simulate(_deck(False, split=2), **opts)
        (port,) = actual.results[0].solution.ports
        expected = np.mean([p.current for p in explicit.results[0].solution.ports])
        self.assertAlmostEqual(port.current, expected, delta=1e-10)
        for a, b in zip(actual.results, explicit.results, strict=True):
            np.testing.assert_allclose(
                a.observations[0].values, b.observations[0].values, rtol=1e-9, atol=1e-12
            )
