"""Rebuild resolved actions separately to check factor and solution lifetimes."""

import unittest
from dataclasses import replace

import numpy as np

from antsolve import parse_program
from antsolve.compat import execute, simulate
from tests.fixtures import FIXTURES, frozen, lifetimes
from tests.fixtures.sequences import decks


def _programs():
    for name, deck in decks():
        yield name, parse_program(deck)
    for name in lifetimes.CASES:
        if name != "stop":
            yield name, parse_program(lifetimes.deck(name), dialect="fixed-bz")
    examples = FIXTURES / "public"
    for name in ("guide01-04", "guide05", "guide06", "guide07-08", "guide09"):
        yield name, parse_program((examples / f"{name}.nec").read_bytes())


def _compare(actual, independent):
    if independent is None:
        if actual is not None:
            raise AssertionError("unexpected power for incident wave")
        return
    scale = np.max(np.abs(independent), initial=0)
    np.testing.assert_allclose(actual, independent, rtol=1e-10, atol=1e-13 * scale, equal_nan=False)


class NumericalState(unittest.TestCase):
    def test_resolved_actions_against_fresh_factorizations(self):
        # A single action can reproduce physical measurements. Coupling,
        # impedance and receiving summaries require earlier actions in the sweep.
        setups = drives = observations = 0
        for name, program in _programs():
            for result in execute(program):
                event = result.execution
                with self.subTest(name=name, job=event.job, ordinal=event.ordinal):
                    setups += event.matrix_setup
                    drives += event.new_solution and not event.matrix_setup
                    observations += not event.new_solution
                    single = replace(
                        event,
                        matrix_setup=True,
                        new_solution=True,
                        coupling=(),
                        receiving_segment=None,
                        impedance_reference=None,
                        group_size=1,
                    )
                    (fresh,) = execute(replace(program, executions=(single,)))
                    _compare(result.impedances, fresh.impedances)
                    for key in (
                        "currents",
                        "patch_currents",
                        "charge",
                        "accepted",
                        "radiated",
                        "loss",
                        "network_loss",
                    ):
                        _compare(getattr(result.solution, key), getattr(fresh.solution, key))
                    for actual, independent in zip(
                        result.observations, fresh.observations, strict=True
                    ):
                        _compare(actual.points, independent.points)
                        _compare(actual.values, independent.values)
        # Exercise all three reuse paths, including fresh drives on a saved matrix.
        self.assertGreater(setups, 0)
        self.assertGreater(drives, 0)
        self.assertGreater(observations, 0)

    def test_saved_load_distinguishes_identical_continuation_models(self):
        # WG preserves the numerical load inside the file, without LD cards.
        # A cache keyed on the continuation model alone would lose this distinction.
        for dialect in ("fixed-bz", "free"):
            with self.subTest(dialect=dialect):
                deck = frozen.deck("bare")
                programs = []
                for loaded in (False, True):
                    saved = simulate(frozen.writer(loaded), dialect=dialect).saves[0].file
                    programs.append(parse_program(deck, dialect=dialect, green=saved))
                a, b = programs
                self.assertEqual(a.executions[0].model, b.executions[0].model)
                first, loaded, repeated = (next(execute(p)) for p in (a, b, a))
                self.assertAlmostEqual(loaded.impedances[0] - first.impedances[0], 9, delta=1e-9)
                self.assertEqual(first.solution.loss, 0)
                self.assertGreater(loaded.solution.loss, 0)
                _compare(repeated.impedances, first.impedances)
