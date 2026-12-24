"""NETWK pivot diagnostics on tiny parallel dipoles in free space."""

import unittest
from unittest.mock import patch

import numpy as np
import torch

from antsolve.compat import simulate
from antsolve.kernels.factr import factr
from antsolve.networks import _network_pivots
from tests.fixtures.circuits import pivot_decks

# Exact rows from both pinned programs, in print order.
FIRST = " PIVOT(  1)=  3.49625663E-11"
ROWS = {
    "small": [FIRST],
    "cut": [" PIVOT(  1)=  6.92417346E-11", FIRST],
    "large": [],
    "asymmetric": [FIRST],
    "pair": [" PIVOT(  1)=  3.77450697E-11", " PIVOT(  2)=  2.39869479E-11"],
    "swap": [" PIVOT(  1)=  6.94380921E-11"],
}


def _warnings(text):
    return [(i, line) for i, line in enumerate(text.splitlines()) if "PIVOT(" in line]


class NetworkPivots(unittest.TestCase):
    def test_recorded_rows_and_sweep_cutoff(self):
        for name, data in pivot_decks().items():
            for dialect in ("fixed-bz", "free"):
                with self.subTest(name=name, dialect=dialect):
                    run = simulate(data, dialect=dialect)
                    self.assertEqual([line for _, line in _warnings(run.listing)], ROWS[name])
                    if name == "cut":
                        counts = [len(r.solution.network_pivots) for r in run.results]
                        self.assertEqual(counts, [1, 1, 0])
                    if name == "asymmetric":
                        lines = run.listing.splitlines()
                        i = lines.index(FIRST)
                        self.assertIn("RMS RELATIVE ASYMMETRY", lines[i - 1])
                        self.assertIn("NETWORK CONNECTION POINTS", lines[i + 4])

    def test_squared_modulus_and_last_tie(self):
        # Row one has larger complex modulus, row two larger L1 norm.
        block = torch.tensor([[5, 0], [3 + 3j, 7]], dtype=torch.complex128)
        lengths = torch.tensor([1e-6, 2e-6], dtype=torch.float64)
        ((step, value),) = _network_pivots(block, lengths)
        self.assertEqual(step, 1)
        self.assertAlmostEqual(value, 25e-12, delta=1e-25)
        block[1, 0] = 3 + 4j
        self.assertEqual(factr(block)[1], [2, 2])

    def test_diagnostic_leaves_solution_and_reused_observations_alone(self):
        data = pivot_decks()["pair"].replace(b"XQ\n", b"XQ\nRP 0 1 1 0 90 0\n")
        with patch("antsolve.networks._network_pivots", return_value=()):
            control = simulate(data)
        run = simulate(data)
        self.assertIs(run.results[0].solution, run.results[1].solution)
        self.assertEqual([line for _, line in _warnings(run.listing)], ROWS["pair"])
        self.assertEqual(run.results[0].impedances, control.results[0].impedances)
        np.testing.assert_array_equal(
            run.results[0].solution.currents, control.results[0].solution.currents
        )
