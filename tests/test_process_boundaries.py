"""Simulation results and deck errors returned by ordinary Python workers."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import fields
import multiprocessing
import os
import pickle
import unittest
from unittest.mock import patch

import numpy as np

from antsolve import Card, DeckError, Unsupported, parse_program
from antsolve.compat import execute, simulate, wire_plan

WIRE = "CE Dipole\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE 0 1\n"
PLOT = WIRE + "EX 0 1 4 0 1\nXQ\nPL 3 1 1\nRP 0 3 1 1500 0 0 45 0\nEN\n"
SAVE = (
    b"CE Save\n"
    b"GW  1    7        0.        0.      -.25        0.        0.       .25      .001\n"
    b"GE\nWG\nEN\n"
)
RESTART = b"CE Restart\nGF\nGE\nEX  0    1    4    0        1.\nXQ\nEN\n"
PROTOCOLS = sorted({4, pickle.DEFAULT_PROTOCOL, pickle.HIGHEST_PROTOCOL})
ERRORS = (
    ("CE\nGW 1 bad\nGE\nEN\n", DeckError, Card(2, "GW", "GW 1 bad"), "invalid integer field 2"),
    (
        WIRE + "FR 2 3 0 0 100 20 220\nEN\n",
        Unsupported,
        Card(4, "FR", "FR 2 3 0 0 100 20 220", (2, 3, 0, 0), (100, 20, 220, 0, 0, 0)),
        "unsupported FR fields",
    ),
)


def _worker():
    run = simulate(PLOT)
    _ = run.results, run.saves, run.listing, run.artifacts
    return os.getpid(), run


def _streamed_results():
    return tuple(execute(parse_program(PLOT)))


class ProcessBoundaries(unittest.TestCase):
    def check_error(self, error, kind, card, reason):
        message = f"line {card.line} ({card.code}): {reason}"
        self.assertIs(type(error), kind)
        self.assertEqual((error.line, error.code), (card.line, card.code))
        self.assertEqual((error.card, error.reason), (card, reason))
        self.assertEqual(error.args, (message,))
        self.assertEqual(str(error), message)

    def check_arrays(self, before, after):
        for field in fields(before):
            original = getattr(before, field.name)
            if isinstance(original, np.ndarray):
                actual = getattr(after, field.name)
                self.assertEqual((actual.dtype, actual.shape), (original.dtype, original.shape))
                self.assertEqual(actual.tobytes(), original.tobytes())
                with self.assertRaises(ValueError):
                    actual.setflags(write=True)

    def test_diagnostics_retain_source_card_and_reason(self):
        for deck, kind, card, reason in ERRORS:
            with self.assertRaises(kind) as caught:
                simulate(deck)
            for protocol in PROTOCOLS:
                with self.subTest(kind=kind, protocol=protocol):
                    error = pickle.loads(pickle.dumps(caught.exception, protocol))
                    self.check_error(error, kind, card, reason)

    def test_bad_decks_leave_the_same_worker_available(self):
        ctx = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=1, mp_context=ctx) as pool:
            pid = pool.submit(os.getpid).result(timeout=60)
            for deck, kind, card, reason in ERRORS:
                with self.assertRaises(kind) as caught:
                    pool.submit(simulate, deck).result(timeout=60)
                self.check_error(caught.exception, kind, card, reason)
            next_pid, run = pool.submit(_worker).result(timeout=60)
        self.assertEqual(pid, next_pid)
        self.assertEqual(run.program.source, PLOT.encode())
        self.assertEqual(set(run.artifacts), {"PLTDAT.NEC", "fort.8"})
        self.assertIn("RADIATION PATTERNS", run.listing)
        with self.assertRaises(ValueError):
            run.results[0].solution.currents.setflags(write=True)

    def test_unread_outputs_stay_lazy_during_transfer(self):
        run = simulate(PLOT, layout="nec1981")
        with (
            patch("antsolve.api.records", side_effect=AssertionError("forced report")),
            patch("antsolve.api.collect", side_effect=AssertionError("forced files")),
        ):
            restored = pickle.loads(pickle.dumps(run))
        self.assertEqual(restored.layout, "nec1981")
        self.assertEqual(restored.artifacts, run.artifacts)
        self.assertIn("RADIATION PATTERNS", restored.listing)

    def test_worker_can_return_streamed_results_without_a_run(self):
        ctx = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=1, mp_context=ctx) as pool:
            first, second = pool.submit(_streamed_results).result(timeout=60)
        self.assertIs(first.solution, second.solution)
        before, observed = _streamed_results()
        self.check_arrays(before.solution, first.solution)
        self.check_arrays(before.solution.geometry, first.solution.geometry)
        (a,), (b,) = observed.observations, second.observations
        self.check_arrays(a, b)
        self.check_arrays(a.pattern, b.pattern)

    def test_selected_measurements_preserve_immutable_buffers_in_isolation(self):
        first, second = _streamed_results()
        (observation,) = second.observations
        for record in (first.solution, first.solution.geometry, observation, observation.pattern):
            for protocol in PROTOCOLS:
                with self.subTest(record=type(record).__name__, protocol=protocol):
                    restored = pickle.loads(pickle.dumps(record, protocol))
                    self.check_arrays(record, restored)

    def test_different_drives_still_share_geometry_after_transfer(self):
        deck = WIRE + "EX 0 1 4 0 1\nXQ\nEX 0 1 5 0 1\nXQ\nEN\n"
        results = tuple(execute(parse_program(deck)))
        for protocol in PROTOCOLS:
            with self.subTest(protocol=protocol):
                first, second = pickle.loads(pickle.dumps(results, protocol))
                self.assertIsNot(first.solution, second.solution)
                self.assertIs(first.solution.geometry, second.solution.geometry)
                self.check_arrays(results[0].solution.geometry, first.solution.geometry)

    def test_low_level_geometry_retains_tensor_inputs(self):
        plan = wire_plan(parse_program(PLOT), index=0)
        original = plan.geometry()
        restored = pickle.loads(pickle.dumps(original))
        for field in fields(original):
            self.assertTrue(getattr(original, field.name).equal(getattr(restored, field.name)))

    def test_cached_report_and_files_preserve_bytes_and_read_only_arrays(self):
        run = simulate(PLOT, layout="nec1981")
        _ = run.results, run.saves, run.listing, run.artifacts
        with (
            patch("antsolve.backend.prepare", side_effect=AssertionError("repeated solve")),
            patch("antsolve.api.records", side_effect=AssertionError("repeated report")),
            patch("antsolve.api.collect", side_effect=AssertionError("repeated files")),
        ):
            for protocol in PROTOCOLS:
                with self.subTest(protocol=protocol):
                    restored = pickle.loads(pickle.dumps(run, protocol))
                    self.assertEqual(restored.listing, run.listing)
                    self.assertEqual(restored.artifacts, run.artifacts)
                    self.assertEqual(restored.cpu_seconds, run.cpu_seconds)
                    with self.assertRaises(TypeError):
                        restored.artifacts["test"] = b""
                    first, second = restored.results
                    self.assertIs(first.execution, restored.program.executions[0])
                    self.assertIs(first.solution, second.solution)
                    solution = run.results[0].solution
                    self.check_arrays(solution, first.solution)
                    self.check_arrays(solution.geometry, first.solution.geometry)
                    (a,), (b,) = run.results[1].observations, second.observations
                    self.check_arrays(a, b)
                    self.check_arrays(a.pattern, b.pattern)

    def test_saved_files_and_restarts_preserve_native_bytes_in_both_profiles(self):
        for dialect, name in (("free", "NGF2D.NEC"), ("fixed-bz", "fort.20")):
            run = simulate(SAVE, dialect=dialect)
            original = run.saves[0].file
            data = run.artifacts[name]
            self.assertIs(original.to_bytes(), data)
            for protocol in PROTOCOLS:
                with self.subTest(dialect=dialect, protocol=protocol):
                    restored = pickle.loads(pickle.dumps(run, protocol))
                    self.assertEqual(restored.artifacts[name], data)
                    saved = restored.saves[0].file
                    self.assertEqual(saved.dialect, dialect)
                    self.assertIs(saved.to_bytes(), restored.artifacts[name])
                    self.check_arrays(original.geometry, saved.geometry)
                    self.check_arrays(original._factors, saved._factors)
                    restart = simulate(RESTART, dialect=dialect, green=saved)
                    listing = restart.listing
                    loaded = pickle.loads(pickle.dumps(restart, protocol))
                    self.assertEqual(loaded.listing, listing)
                    self.assertEqual(loaded.results[0].execution.green.external.to_bytes(), data)
