"""Check active EK/KH effects separately from scheduled rebuilds and cancellations."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from compatibility.sequences import probes
from experiments.galerkin import sinusoidal
from experiments.solvers import NEC2, Galerkin
from experiments.solvers.controls import CASES, KH, MODELS, deck, effect
from experiments.solvers.replay import _SharedNEC2, _independent
from necneo import Unsupported, parse_program, wire_plan
from necneo.kernels import fields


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
            solvers = [_SharedNEC2()]
            if name == "load_GN1":
                solvers.append(Galerkin())
            else:
                with patch.object(Galerkin, "prepare", side_effect=AssertionError):
                    with self.assertRaisesRegex(Unsupported, "EK or nondefault KH"):
                        Galerkin().simulate(data, subdivisions=2)
            for solver in solvers:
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

    def test_galerkin_rejects_active_choices_and_uses_no_distance_cutoff(self):
        for card in ("EK", KH):
            with self.assertRaisesRegex(Unsupported, card[:2]):
                Galerkin().simulate(deck("single", card).split("NE ")[0] + "XQ\nEN\n")
        text = deck("single")
        p = _plan(text)
        g = p.geometry()
        abc = sinusoidal.solve(p, g).abc
        e, h = Galerkin().simulate(text).results
        points = e.observations[0].points.copy()
        direct, magnetic = fields(g, abc, points, kh=None)
        truncated, _ = fields(g, abc, points, plan=p)
        self.assertGreater(np.max(abs(direct - truncated)), 1e-4)
        np.testing.assert_allclose(e.observations[0].values, direct, rtol=1e-8, atol=1e-11)
        np.testing.assert_allclose(h.observations[0].values, magnetic, rtol=1e-8, atol=1e-11)
