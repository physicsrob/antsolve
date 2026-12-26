"""Small saved rankings of signed changes between two alternatives."""

from unittest import TestCase

from examples._comparison import rank_changes


def _rank(refinements):
    return rank_changes(("control", "installed"), refinements,
                        practical_margin=1.0, numerical_margin=0.25)


class InstalledComparisonTests(TestCase):
    def test_physical_reversal_names_both_keys(self):
        direct, detour = (7.1e6, "direct"), (7.1e6, "detour")
        baseline = {direct: 4.0, detour: -4.0}
        status, witnesses, _ = _rank({
            "length": {0: baseline, 1: {direct: 4.1, detour: -3.9}, 2: baseline},
            "integration": {0: baseline, 1: {direct: 3.9, detour: -4.1}, 2: baseline},
        })
        self.assertEqual((status, witnesses), ("physical reversal", (direct, detour)))

    def test_mesh_reversal_remains_unresolved_after_stable_tail(self):
        tiny = {i: {"hole": value} for i, value in enumerate((-0.01, 0.01, 0.02))}
        self.assertEqual(_rank({"mesh": tiny})[0], "unresolved")
        status, keys, evidence = _rank({
            "mesh": {level: {"wall": delta} for level, delta in enumerate((2, -3, -3, -3))},
            "integration": {0: {"wall": 2}, 1: {"wall": 1.9}, 2: {"wall": 2}},
        })
        self.assertEqual((status, keys), ("unresolved", ("wall",)))
        self.assertEqual(evidence["wall"], ("unresolved", ("mesh", 1, -3),
                                            ("mesh", 0, 2)))

    def test_requires_evidence_and_reports_limiting_key(self):
        baseline = {"near": 1.5, "far": 2}
        self.assertEqual(_rank({"mesh": {0: baseline, 1: baseline}})[0], "unresolved")
        self.assertEqual(_rank({"mesh": dict.fromkeys(range(3), baseline)})[:2],
                         ("installed", ("near",)))
        close = {"near": 1, "far": 2}
        self.assertEqual(_rank({"mesh": dict.fromkeys(range(3), close)})[:2],
                         ("too close", ("near",)))
        with self.assertRaisesRegex(ValueError, "refinement grid"):
            _rank({"mesh": {0: baseline, 1: {"far": 2}, 2: baseline}})

    def test_equal_failure_totals_hide_different_failing_builds(self):
        control = {"build A": 1, "build B": 0}
        installed = {"build A": 0, "build B": 1}
        self.assertEqual(sum(control.values()), sum(installed.values()))
        improvements = {build: control[build] - installed[build] for build in control}
        status, witnesses, _ = rank_changes(
            ("control", "installed"), {"mesh": dict.fromkeys(range(3), improvements)},
            practical_margin=0, numerical_margin=0,
        )
        self.assertEqual((status, witnesses), ("physical reversal", ("build A", "build B")))
