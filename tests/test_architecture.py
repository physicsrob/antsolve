"""Dependency and reuse contracts for the installed backend."""

import ast
import unittest
from graphlib import TopologicalSorter
from pathlib import Path
from typing import get_type_hints
from unittest.mock import patch

import numpy as np

import necneo
from necneo.kernels import Plan

ROOT = Path(__file__).resolve().parents[1] / "necneo"
WIRE = "CE Common case\nGW 1 11 0 0 -.24 0 0 .24 .001\nGE\n"


def _module(path):
    name = path.relative_to(ROOT.parent).with_suffix("").as_posix().replace("/", ".")
    return name.removesuffix(".__init__")


def _dependencies(path, names):
    package = _module(path.parent / "__init__.py")
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.Import):
            yield from (alias.name for alias in node.names)
        if isinstance(node, ast.ImportFrom):
            prefix = node.module or ""
            if node.level:
                parent = package.split(".")[: len(package.split(".")) - node.level + 1]
                prefix = ".".join(parent + ([prefix] if prefix else []))
            for alias in node.names:
                child = prefix + "." + alias.name
                yield child if child in names else prefix


def _internal(deps):
    return {name for name in deps if name.partition(".")[0] == "necneo"}


class Boundaries(unittest.TestCase):
    def test_package_root_imports_are_visible_to_dependency_checks(self):
        path = ROOT / "kernels" / "wire.py"
        names = {"necneo", "necneo.program"}
        for source in ("import necneo", "from necneo import simulate", "from .. import Program"):
            with self.subTest(source=source), patch.object(Path, "read_text", return_value=source):
                self.assertEqual(_internal(_dependencies(path, names)), {"necneo"})
        with patch.object(Path, "read_text", return_value="from .. import program"):
            self.assertEqual(_internal(_dependencies(path, names)), {"necneo.program"})

    def test_package_dependencies_are_acyclic_and_research_is_external(self):
        modules = {_module(p): p for p in ROOT.rglob("*.py")}
        graph = {}
        # Only the public design entry points may choose a solver. Physical
        # layout, meshing, solutions and measurements remain independent.
        design_callers = {"necneo.design", "necneo.design.selection"}
        views = (
            "necneo.listing",
            "necneo.writer",
            "necneo.plots",
            "necneo.products",
            "necneo.files",
        )
        for name, path in modules.items():
            deps = set(_dependencies(path, modules))
            self.assertFalse(
                {d.split(".")[0] for d in deps}
                & {"compatibility", "experiments", "tests", "scipy", "PyNEC", "research"},
                name,
            )
            internal = _internal(deps)
            # An import through __init__ can bypass a layer boundary even
            # if the public name is re-exported by another module.
            self.assertNotIn("necneo", internal, name)
            graph[name] = internal
            if name.startswith("necneo.kernels"):
                self.assertFalse({d for d in internal if not d.startswith("necneo.kernels")}, name)
            if name.startswith("necneo.design"):
                self.assertFalse(
                    {
                        d
                        for d in internal
                        if d != "necneo.model"
                        and not (name in design_callers and d == "necneo.solvers")
                        and not d.startswith(("necneo.kernels", "necneo.design"))
                    },
                    name,
                )
            elif name != "necneo" and not name.startswith("necneo.solvers"):
                self.assertFalse({d for d in internal if d.startswith("necneo.design")}, name)
            if name not in {
                "necneo",
                "necneo.compat",
                "necneo.__main__",
                *design_callers,
            } and not name.startswith("necneo.solvers"):
                self.assertFalse({d for d in internal if d.startswith("necneo.solvers")}, name)
            if name in ("necneo.model", "necneo.cards"):
                self.assertEqual(internal, set(), name)
            if name in ("necneo.program", "necneo.backend", "necneo.system", "necneo.results"):
                self.assertFalse(any(d.startswith(views) for d in internal), name)
            if name.startswith(views):
                self.assertFalse(
                    internal & {"necneo.api", "necneo.program", "necneo.backend", "necneo.system"},
                    name,
                )
        list(TopologicalSorter(graph).static_order())

    def test_api_types_resolve_and_public_entry_points_agree(self):
        # Additions are compatible. Removing an established export needs review.
        required = {
            "Asymmetry",
            "Card",
            "Cliff",
            "Coupling",
            "DeckError",
            "Execution",
            "Galerkin",
            "GreenResult",
            "Grid",
            "GroundTable",
            "ImpedanceSweep",
            "Model",
            "Modern",
            "compat",
            "NEC2",
            "Network",
            "Observation",
            "Patch",
            "Pattern",
            "PlaneWave",
            "Port",
            "Program",
            "RadialScreen",
            "ReceivingPattern",
            "Result",
            "Run",
            "SavedGreen",
            "Solution",
            "Unsupported",
            "Wire",
            "execute",
            "parse_program",
            "read_green",
            "read_grid",
            "simulate",
            "wire_plan",
        }
        self.assertFalse(required.difference(necneo.__all__))
        for name in necneo.__all__:
            obj = getattr(necneo, name)
            with self.subTest(name=name):
                get_type_hints(obj)
        deck = WIRE + "EX 0 1 6 0 1\nRP 0 181 1 1000 0 0 1\nEN\n"
        batch = necneo.simulate(deck)
        compiled = necneo.parse_program(deck)
        self.assertEqual(batch.program, compiled)
        stream = tuple(necneo.execute(compiled))
        self.assertEqual(len(batch.actions), len(stream))
        np.testing.assert_array_equal(
            stream[0].solution.currents, batch.results[0].solution.currents
        )
        np.testing.assert_array_equal(
            stream[0].observations[0].values, batch.results[0].observations[0].values
        )
        with patch.object(Plan, "assemble", side_effect=AssertionError):
            self.assertIn("RADIATION PATTERNS", batch.listing)
            self.assertIn("RADIATION PATTERNS", batch.render(layout="nec1981"))
            self.assertEqual(dict(batch.artifacts), {})

    def test_legacy_wire_plan_points_to_explicit_compatibility_mode(self):
        program = necneo.parse_program(WIRE + "EX 0 1 6 0 1\nXQ\nEN\n")
        with self.assertWarnsRegex(DeprecationWarning, "necneo.compat.wire_plan"):
            original = necneo.wire_plan(program)
        self.assertIsInstance(original, Plan)
        current = necneo.compat.wire_plan(program)
        self.assertIsInstance(current, Plan)
        np.testing.assert_array_equal(original.solve()[0], current.solve()[0])

    def test_static_wires_and_geometry_storage_follow_lifetime(self):
        # Geometry templates live through the sweep. The normalized geometry
        # snapshot is shared by drives at one frequency, never across frequencies.
        run = necneo.simulate(WIRE + "FR 0 2 0 0 200 10\nEX 1 3 2 0 10 30 20 5 10\nXQ\nEN\n")
        self.assertEqual(len(run.actions), 12)
        self.assertEqual(len({id(e.model.wires) for e in run.program.executions}), 1)
        self.assertEqual(len({id(r.solution.geometry) for r in run.results}), 2)
        self.assertEqual(len({id(r.solution.currents) for r in run.results}), 12)
        with self.assertRaises(ValueError):
            run.results[0].solution.geometry.direction.setflags(write=True)
        self.assertIsNot(run.results[0].solution.geometry, run.results[6].solution.geometry)
