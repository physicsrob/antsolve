"""Check the import boundary of the two checkout solvers and their callers."""

from graphlib import TopologicalSorter
from inspect import signature
import sys
from typing import get_type_hints
import unittest

import necneo
from experiments import solvers
from tests.test_architecture import ROOT, _dependencies, _module


def _reachable(graph, *roots):
    seen = set()
    queue = list(roots)
    while queue:
        name = queue.pop()
        if name not in seen:
            seen.add(name)
            queue.extend(graph.get(name, ()))
    return seen


class SolverArchitecture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        files = {
            _module(path): path
            for directory in (ROOT, ROOT.parent / "experiments")
            for path in directory.rglob("*.py")
        }
        # The installed package has its own dependency tests. Stop at its
        # imports here so a direct dependency on the deck layer stays visible.
        cls.graph = {
            name: set(_dependencies(path, files))
            for name, path in files.items()
            if name.startswith("experiments")
        }

    def test_callers_do_not_become_solver_dependencies(self):
        reachable = _reachable(
            self.graph, "experiments", "experiments.solvers", "experiments.galerkin"
        )
        allowed = sys.stdlib_module_names | {"torch", "numpy", "experiments", "necneo"}
        self.assertFalse({name for name in reachable if name.partition(".")[0] not in allowed})
        clients = {"controls", "coverage", "replay", "resources", "study"}
        runtime = {name for name in reachable if name.startswith("experiments.")}
        for name in runtime:
            if name.startswith("experiments.solvers."):
                self.assertNotIn(name.split(".")[2], clients)
            else:
                self.assertIn(
                    name,
                    {
                        "experiments.solvers",
                        "experiments.galerkin",
                        "experiments.galerkin.fields",
                        "experiments.galerkin.sinusoidal",
                    },
                )
        list(
            TopologicalSorter({name: self.graph[name] & runtime for name in runtime}).static_order()
        )

    def test_numerical_work_is_independent_of_both_adapters(self):
        numerical = _reachable(
            self.graph,
            "experiments.solvers.problem",
            "experiments.solvers.kernels",
            "experiments.solvers.extension",
        )
        for name in numerical:
            if name.startswith("necneo"):
                self.assertTrue(
                    name.startswith("necneo.kernels")
                    or name in {"necneo.model", "necneo.design.physical", "necneo.topology"},
                    name,
                )
        deck, design = "experiments.solvers.deck", "experiments.solvers.design"
        self.assertFalse(
            numerical & {deck, design, "experiments.solvers.api", "experiments.solvers"}
        )
        self.assertNotIn(deck, _reachable(self.graph, design))
        self.assertNotIn(design, _reachable(self.graph, deck))

    def test_two_methods_keep_one_caller_contract(self):
        self.assertTrue({"NEC2", "Galerkin", "PerfectGround", "SeriesLoad"} <= set(solvers.__all__))
        for verb in ("solve", "simulate", "execute", "read_green"):
            with self.subTest(verb=verb):
                first = getattr(solvers.NEC2(), verb)
                second = getattr(solvers.Galerkin(), verb)
                self.assertEqual(signature(first), signature(second))
                self.assertEqual(get_type_hints(first), get_type_hints(second))
                installed = getattr(necneo.design if verb == "solve" else necneo, verb)
                for name, param in signature(installed).parameters.items():
                    current = signature(first).parameters[name]
                    self.assertEqual((param.kind, param.default), (current.kind, current.default))
