"""Negative controls for the checkout audit, independent of formulation accuracy."""

import csv
from dataclasses import replace
import unittest

import numpy as np

import necneo
from experiments.solvers import coverage


class CapabilityAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = {c.name: c for c in coverage.cases()}

    def run_case(self, name):
        case = self.inputs[name]
        return necneo.simulate(case.data, dialect=case.dialect)

    def test_inventory_and_active_features(self):
        with coverage.CSV.open() as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([r["case"] for r in rows], list(self.inputs))
        excluded = [r["case"] for r in rows if r["installed"] == "excluded"]
        self.assertEqual(excluded, ["public/funet-ra20x4", "public/funet-tonna"])
        seen = set()
        for row in rows:
            case = self.inputs[row["case"]]
            program = necneo.parse_program(case.data, dialect=case.dialect)
            self.assertEqual(row["features"].split(), coverage.features(program))
            if case.name not in excluded:
                seen.update(row["features"].split())
        required = set(
            "free GN0 GN1 GN2 screen EK KH NT TL CP SP SM SC mixed contact WG GF NX PL reuse redrive sweep".split()
        )
        required.update(f"EX{k}" for k in [0, 1, 2, 3, 5])
        required.update(f"LD{k}" for k in range(6))
        required.update(f"RP{k}" for k in range(7))
        self.assertFalse(required - seen)

    def test_complete_wire_cases_through_all_three_paths(self):
        for name in ("schedule/circuit", "schedule/coupling", "plot/geometry_gain"):
            with self.subTest(name=name):
                self.assertEqual(coverage.audit(self.inputs[name])[-3:], ("ok",) * 3)

    def test_magnitudes_may_differ_but_not_samples_or_finiteness(self):
        baseline = self.run_case("ground/rp2")
        (result,) = baseline.results
        (obs,) = result.observations

        def changed(**values):
            action = replace(result, observations=(replace(obs, **values),))
            return replace(baseline, actions=(action,))

        trial = changed(values=obs.values * 1.25)
        coverage.compare(baseline, trial, historical=False)
        with self.assertRaisesRegex(ValueError, "values"):
            coverage.compare(baseline, trial, historical=True)
        for fault in (
            dict(values=obs.values[:-1]),
            dict(values=obs.values * np.nan),
            dict(points=obs.points[::-1]),
        ):
            with self.assertRaises(ValueError):
                coverage.compare(baseline, changed(**fault), historical=False)

    def test_addresses_and_reuse(self):
        run = self.run_case("schedule/circuit")
        first, second, third = run.actions
        wrong = replace(first.solution, terminals=first.solution.terminals[::-1])
        with self.assertRaisesRegex(ValueError, "terminals"):
            coverage.compare(
                run,
                replace(run, actions=(replace(first, solution=wrong), second, third)),
                historical=False,
            )
        extra = replace(second, solution=replace(second.solution))
        with self.assertRaisesRegex(ValueError, "reuse"):
            coverage.compare(run, replace(run, actions=(first, extra, third)), historical=False)
        run = self.run_case("schedule/coupling")
        last = replace(run.actions[-1], coupling=run.actions[-1].coupling[::-1])
        with self.assertRaisesRegex(ValueError, "coupling"):
            coverage.compare(run, replace(run, actions=(*run.actions[:-1], last)), historical=False)

    def test_side_files_are_read(self):
        for name in ("plot/geometry_gain", "save/write"):
            run = self.run_case(name)
            altered = replace(run)
            altered.__dict__["artifacts"] = {k: v[:-1] for k, v in run.artifacts.items()}
            with self.subTest(name=name), self.assertRaises(ValueError):
                coverage.compare(run, altered, historical=False)
