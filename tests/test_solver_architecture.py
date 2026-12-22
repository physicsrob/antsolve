"""Guard the two installed solvers against dependencies on callers and study code."""

import sys
import unittest
from inspect import signature
from typing import get_type_hints
from unittest.mock import patch

import antsolve
from antsolve import design, solvers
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
        files = {_module(path): path for path in ROOT.rglob("*.py")}
        # Stop at the rest of the installed package. Its imports have
        # separate dependency tests in test_architecture.
        cls.graph = {
            name: set(_dependencies(path, files))
            for name, path in files.items()
            if name.startswith("antsolve.solvers")
        }

    def test_runtime_needs_only_declared_dependencies(self):
        available = sys.stdlib_module_names | {"torch", "numpy", "antsolve"}
        for module, deps in self.graph.items():
            self.assertFalse({d for d in deps if d.partition(".")[0] not in available}, module)

    def test_numerical_work_is_independent_of_both_adapters(self):
        numerical = _reachable(
            self.graph,
            "antsolve.solvers.problem",
            "antsolve.solvers.kernels",
            "antsolve.solvers.extension",
        )
        for name in numerical:
            if name.startswith("antsolve") and name not in self.graph:
                self.assertTrue(
                    name.startswith("antsolve.kernels")
                    or name in {"antsolve.model", "antsolve.design.physical", "antsolve.topology"},
                    name,
                )
        deck, physical = "antsolve.solvers.deck", "antsolve.solvers.design"
        self.assertFalse(numerical & {deck, physical, "antsolve.solvers.api", "antsolve.solvers"})
        self.assertNotIn(deck, _reachable(self.graph, physical))
        self.assertNotIn(physical, _reachable(self.graph, deck))

    def test_axial_and_coated_line_do_not_depend_on_the_surface_solver(self):
        for package in ("antsolve.solvers.axial", "antsolve.solvers.coated"):
            roots = [name for name in self.graph if name.startswith(package)]
            self.assertTrue(roots, package)
            dependencies = _reachable(self.graph, *roots)
            self.assertFalse(
                {n for n in dependencies if n.startswith("antsolve.solvers.joint")}, package
            )

    def test_surface_imports_retain_the_shared_conventions(self):
        from antsolve.solvers import _conventions
        from antsolve.solvers.joint import budget, mesh, ports, types

        for module, names in (
            (types, ("ETA", "K_PER_HZ", "_shape", "_tensor")),
            (budget, ("_positive",)),
            (mesh, ("_check_fixed",)),
            (ports, ("voltage", "accepted")),
        ):
            for name in names:
                self.assertIs(getattr(module, name), getattr(_conventions, name))

    def test_surface_solve_forwards_preparation_and_drive_options(self):
        from antsolve.solvers.joint.solve import SurfaceSystem

        solver = antsolve.DefaultSolver()
        setup = signature(solver.prepare_surfaces).parameters
        drive = dict(signature(SurfaceSystem.solve).parameters)
        del drive["self"]
        self.assertEqual(set(drive), {"epsilon_r", "jacket", "shifts", "voltage", "incident"})
        self.assertEqual(dict(signature(solver.solve_surfaces).parameters), {**setup, **drive})

        port = object()
        geometry = {key: object() for key in setup if key != "port"}
        excitation = {key: object() for key in drive}
        with patch.object(antsolve.DefaultSolver, "prepare_surfaces", autospec=True) as prepare:
            result = solver.solve_surfaces(port, **geometry, **excitation)
            prepare.assert_called_once_with(solver, port, **geometry)
            prepare.return_value.solve.assert_called_once_with(**excitation)
            self.assertIs(result, prepare.return_value.solve.return_value)

    def test_two_methods_keep_one_caller_contract(self):
        self.assertIs(antsolve.NEC2, solvers.NEC2)
        self.assertIs(antsolve.Galerkin, solvers.Galerkin)
        self.assertEqual(signature(design.solve), signature(antsolve.NEC2().solve))
        self.assertIs(signature(design.optimize_mesh).parameters["solve"].default, design.solve)
        for verb in ("solve", "simulate", "execute", "read_green"):
            with self.subTest(verb=verb):
                first = getattr(antsolve.NEC2(), verb)
                second = getattr(antsolve.Galerkin(), verb)
                self.assertEqual(signature(first), signature(second))
                self.assertEqual(get_type_hints(first), get_type_hints(second))
                installed = getattr(design if verb == "solve" else antsolve, verb)
                for name, param in signature(installed).parameters.items():
                    current = signature(first).parameters[name]
                    self.assertEqual((param.kind, param.default), (current.kind, current.default))

    def test_research_entry_points_share_the_installed_numerical_code(self):
        from experiments import solvers as earlier

        self.assertIs(earlier.NEC2, antsolve.NEC2)
        self.assertIs(earlier.Galerkin, antsolve.Galerkin)
        self.assertTrue({"NEC2", "Galerkin", "PerfectGround", "SeriesLoad"} <= set(earlier.__all__))
