"""Check active EK/KH effects separately from scheduled rebuilds and cancellations."""

import unittest
from dataclasses import replace
from unittest.mock import patch

import numpy as np
import torch

from compatibility.sequences import probes
from experiments.solvers.controls import CASES, KH, MODELS, deck, effect
from experiments.solvers.replay import _independent, _SharedNEC2
from antsolve import NEC2, Galerkin, parse_program
from antsolve.compat import wire_plan
from antsolve.kernels import fields
from antsolve.solvers import sinusoidal
from antsolve.solvers.integrals import source, windows
from tests.test_solver_ground import _prepare, wire_matrix


def _plan(text):
    return wire_plan(parse_program(text), index=0)


def check_controls(solver, subdivisions=1, *, loads=True):
    """Compare NEC-2 controls on original or internally bisected intervals.

    The reference explicitly splits the wire and distributes the feed. When
    loaded, keep one series component at the original port. A literal range of
    LD cards on the explicitly bisected model would duplicate the component.
    """
    points = np.array([[x, 0.003, 0.003] for x in (0.003, 0.603, 1.203)])
    for case, control in CASES:
        plan = _plan(deck(case, control, split=subdivisions))
        geometry = plan.geometry()
        abc = plan.solve(geometry)[-1]
        current = (abc[0] + abc[2])[plan.feeds].mean().item()
        reference = fields(geometry, abc, points, plan=plan)
        for load in ((False, True) if loads else (False,)):
            text = deck(case, control, load=load)
            run = solver.simulate(text, subdivisions=subdivisions)
            np.testing.assert_equal(run.subdivisions, subdivisions)
            electric, magnetic = run.results
            if electric.solution is not magnetic.solution:
                raise AssertionError("second observation should reuse the driven solution")
            z = 12 + 2j * np.pi * 299_800_000 * 5e-9 if load else 0
            feed = 1 / (1 / current + z)
            np.testing.assert_allclose(electric.impedances[0], 1 / feed, rtol=1e-8)
            np.testing.assert_allclose(
                electric.solution.loss, z.real * abs(feed) ** 2 / 2, rtol=1e-8
            )
            for expected, result in zip(reference, run.results, strict=True):
                (actual,) = result.observations
                np.testing.assert_allclose(actual.points, points, atol=1e-15, rtol=0)
                np.testing.assert_allclose(
                    actual.values, expected * (1 - z * feed), rtol=1e-8, atol=1e-11
                )


class WireControls(unittest.TestCase):
    def test_galerkin_ek_fields_before_testing_against_tighter_romberg(self):
        for case in ("close", "far", "bend"):
            text = (
                deck(case, "EK")
                if case != "bend"
                else (MODELS / "bend.nec").read_text().replace("EX ", "EK\nEX ")
            )
            plan = _plan(text)
            plan.profile = replace(plan.profile, romberg_tolerance=1e-9)
            g = plan.geometry()
            # At the centers compare both the positive and negative ends
            # against the historical adaptive source integral. Integrated
            # testing evaluates the same kernel at many off-center points.
            a, b, c = plan.interactions(g, slice(None))
            pair = windows.pairs(g, torch.arange(plan.n**2))
            probes = source.field(plan, g, pair, pair.delta, pair.u, cutoff=plan.kh)
            ref = torch.stack((-a, -b, a - c), -1)
            torch.testing.assert_close(probes.view_as(ref), ref, rtol=1e-7, atol=1e-7)

    def test_cutoff_divides_test_intervals_without_moving_ports(self):
        for control in ("", "EK"):
            plan = _plan(deck("far", control))
            g = plan.geometry()
            trial = sinusoidal._trial(plan, g)
            cutoff = 1.204
            pair = windows.pairs(g, 3 * plan.n + torch.arange(plan.n))
            lo, hi = windows.clipped(pair, cutoff)
            # Two vertical wires, wavelength = 1 m. The axial offset
            # solves 1.2² + .001² + dz² = KH², including observation radius.
            dz = (cutoff**2 - 1.2**2 - 0.001**2) ** 0.5
            z = g.center[:, 2]
            local = torch.cat((lo[lo.abs() < pair.S], hi[hi.abs() < pair.S]))
            np.testing.assert_allclose(
                local.sort().values, np.sort([z[11] - dz, z[9] + dz]), atol=1e-13
            )
            owner, s, w = windows.points(pair, 12, cuts=(lo, hi))
            for k in range(5):
                exact = 0 if k % 2 else 2 * pair.S ** (k + 1) / (k + 1)
                actual = torch.zeros_like(pair.S).index_add(0, owner, s**k * w)
                torch.testing.assert_close(
                    actual, torch.zeros_like(pair.S) + exact, rtol=1e-10, atol=1e-15
                )
            plan.kh = cutoff
            a, mean = wire_matrix(plan, g, trial)
            b, other = wire_matrix(plan, g, trial, order=32)
            torch.testing.assert_close(mean, other)
            self.assertLess((a - b).norm().item() / b.norm().item(), 1e-9)
            plan.kh = None
            full, _ = wire_matrix(plan, g, trial)
            self.assertGreater((full - a).norm().item(), 1e-5)

    def test_nec2_controls_and_series_load(self):
        check_controls(NEC2())
        check_controls(_SharedNEC2())
        check_controls(NEC2(), subdivisions=2)

    def test_projection_and_current_are_separate(self):
        # Keep the current expansion fixed first. Direct H should then be
        # unchanged. Solving again changes H only when the matrix changes.
        for case, control in CASES:
            with self.subTest(case=case, control=control):
                matrix, impedance, e, h, fixed_e, fixed_h = effect(case, control)
                self.assertGreater(e, 1e-4)
                self.assertGreater(fixed_e, 1e-4)
                self.assertEqual(fixed_h, 0)
                if case == "single":
                    self.assertEqual((matrix, impedance, h), (0, 0, 0))
                else:
                    self.assertGreater(matrix, 1e-6)
                    self.assertGreater(impedance, 1e-3)
                    self.assertGreater(h, 1e-5)

    def test_distant_blocks_switch_before_ek(self):
        # All same-wire paths are shorter than one wavelength, all paths
        # between wires are longer. No basis function spans the two wires.
        matrices = []
        for control in ("", "EK", KH, "EK\n" + KH):
            p = _plan(deck("far", control))
            g = p.geometry()
            matrices.append(p.assemble(g, p.basis(g)).numpy())
        ordinary, extended, full, both = matrices
        same = np.equal.outer(np.arange(14) // 7, np.arange(14) // 7)
        np.testing.assert_array_equal(ordinary[same], full[same])
        np.testing.assert_array_equal(extended[same], both[same])
        np.testing.assert_array_equal(ordinary[~same], extended[~same])
        self.assertGreater(np.max(abs(full[~same] - ordinary[~same])), 1e-4)
        self.assertGreater(np.max(abs(both[~same] - full[~same])), 1e-10)

    def test_electric_projection_drops_the_sine_term_at_exactly_kh(self):
        # Unit test of one sine component of the electric field operator.
        # At exactly one wavelength the lumped element has zero sine moment.
        p = _plan(deck("single"))
        g = p.geometry()
        zero = torch.zeros_like(p.voltage)
        sine = zero.clone()
        sine[3] = 1
        abc = (zero, sine, zero)
        xyz = [[0.6, 0, 0.8]]
        self.assertEqual(g.wavelength.item(), 1)
        e, h = fields(g, abc, xyz, plan=p)
        full, same_h = fields(g, abc, xyz, kh=None)
        np.testing.assert_array_equal(e, np.zeros_like(e))
        self.assertGreater(np.max(abs(full)), 1e-4)
        self.assertGreater(np.max(abs(h)), 1e-8)
        np.testing.assert_array_equal(h, same_h)

    def test_ek_falls_back_only_at_the_bent_ends(self):
        text = (MODELS / "bend.nec").read_text().replace("EX ", "EK\nEX ")
        ends = _plan(text).ek_ends
        np.testing.assert_array_equal(np.flatnonzero(~ends[1].numpy()), [9])
        np.testing.assert_array_equal(np.flatnonzero(~ends[-1].numpy()), [10])

    def test_controls_change_load_groups_even_if_distant_pairs_are_absent(self):
        cases = {p.name: p.deck for p in probes()}
        for name in ("load_EK", "load_KH", "pending_loads"):
            events = parse_program(cases[name]).executions
            active = [[ld[2] for ld in event.model.loads] for event in events]
            expected = [[5], [5], [5, 15]] if name == "pending_loads" else [[15], [15]]
            self.assertEqual(active, expected)
            self.assertTrue(events[-1].matrix_setup)

    def test_mixed_load_sequences_on_supplied_and_refined_intervals(self):
        cases = {p.name: p.deck for p in probes()}
        for name in ("load_EK", "load_KH", "pending_loads", "load_GN1"):
            data = cases[name]
            for solver in (_SharedNEC2(), Galerkin()):
                for k in (1, 2):
                    with self.subTest(name=name, solver=solver.name, parts=k):
                        run = solver.simulate(data, subdivisions=k)
                        for result in run.results:
                            self.assertGreater(result.solution.loss, 0)
                            _independent(solver, run.program, result)

    def test_restored_settings_and_pending_cards_are_harmless(self):
        prefix = deck("single").split("NE ")[0]
        text = prefix + f"XQ\nEK\nEK -1\n{KH}\nKH 0 0 0 0 1\nXQ\nEK\n{KH}\nEN\n"
        for solver in (NEC2(), Galerkin()):
            initial, restored = solver.simulate(text).results
            self.assertTrue(restored.execution.matrix_setup)
            self.assertFalse(restored.execution.model.ek)
            self.assertEqual(restored.execution.kh, 1)
            np.testing.assert_allclose(initial.impedances, restored.impedances)

    def test_restart_recovers_the_original_solution_after_both_switches(self):
        prefix = deck("far").split("NE ")[0]
        text = prefix + f"XQ\n{KH}\nXQ\nEK\nXQ\nEK -1\nKH 0 0 0 0 1\nXQ\nEN\n"
        results = NEC2().simulate(text).results
        self.assertTrue(all(r.execution.matrix_setup for r in results))
        initial, full, extended, restored = [r.impedances[0] for r in results]
        self.assertGreater(abs(initial - full), 1e-3)
        self.assertGreater(abs(extended - full), 1e-3)
        self.assertAlmostEqual(restored, initial, delta=1e-9)

    def test_galerkin_default_integrates_all_pairs(self):
        text = deck("single")
        p = _plan(text)
        system, response = _prepare(text)
        g, abc = system.geometry, response._abc
        e, h = Galerkin().simulate(text).results
        points = e.observations[0].points.copy()
        direct, magnetic = fields(g, abc, points, kh=None, profile=system.plan.profile)
        truncated, _ = fields(g, abc, points, kh=p.kh)
        self.assertGreater(np.max(abs(direct - truncated)), 1e-4)
        np.testing.assert_allclose(e.observations[0].values, direct, rtol=1e-8, atol=1e-11)
        np.testing.assert_allclose(h.observations[0].values, magnetic, rtol=1e-8, atol=1e-11)

    def test_explicit_one_wavelength_control_and_reset_at_next_job(self):
        text = deck("single", "KH 0 0 0 0 1").replace("EN\n", "NX\n") + deck("single")
        with patch("antsolve.backend.execute", side_effect=AssertionError):
            run = Galerkin().simulate(text)
        e1, h1, e2, h2 = run.results
        self.assertTrue(e1.execution.kh_explicit)
        self.assertFalse(e2.execution.kh_explicit)
        self.assertEqual(run.listing.count("APPROXIMATE INTEGRATION EMPLOYED"), 1)
        np.testing.assert_allclose(e1.impedances, e2.impedances, rtol=1e-11)
        self.assertGreater(np.max(abs(e1.observations[0].values - e2.observations[0].values)), 1e-4)
        np.testing.assert_allclose(h1.observations[0].values, h2.observations[0].values, rtol=1e-11)

    def test_changes_are_active_in_an_integrated_solve(self):
        for case, setting in (
            ("close", "EK"),
            ("far", "KH 0 0 0 0 1"),
            ("far", "EK\nKH 0 0 0 0 1"),
        ):
            for k in (1, 2):
                opts = dict(subdivisions=k)
                base, controlled, loaded = [
                    Galerkin().simulate(deck(case, choice, load=load), **opts)
                    for choice, load in (("", False), (setting, False), (setting, True))
                ]
                a, b, c = (r.results[0] for r in (base, controlled, loaded))
                self.assertGreater(abs(a.impedances[0] - b.impedances[0]), 1e-5)
                self.assertEqual("EXTENDED THIN WIRE" in controlled.listing, "EK" in setting)
                self.assertEqual("APPROXIMATE INTEGRATION" in controlled.listing, "KH" in setting)
                z = 12 + 2j * np.pi * 299.8e6 * 5e-9
                self.assertAlmostEqual(c.impedances[0] - b.impedances[0], z, delta=1e-6)
                for bare, added in zip(controlled.results, loaded.results, strict=True):
                    scale = b.impedances[0] / (b.impedances[0] + z)
                    np.testing.assert_allclose(
                        added.observations[0].values,
                        scale * bare.observations[0].values,
                        rtol=1e-7,
                        atol=1e-10,
                    )
