"""Shared collocation retains historical GN 2 tables and the chosen NH convention."""

from unittest.mock import patch
import unittest

import numpy as np

from compatibility.contracts.probes import record
import necneo
from necneo.kernels import somnec
from experiments.solvers import Galerkin, NEC2
from experiments.solvers.replay import _SharedNEC2, _untimed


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
                        reference = necneo.simulate(_deck(fixed, split=k), **options)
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
        with patch.object(_SharedNEC2, "prepare", side_effect=AssertionError):
            with self.assertRaisesRegex(necneo.Unsupported, "matching SOMNEC table"):
                _SharedNEC2().simulate(sequence, ground_table=self.table)
        with patch.object(somnec, "generate", side_effect=AssertionError):
            with self.assertRaisesRegex(necneo.Unsupported, "GN 2"):
                Galerkin().simulate(text)
