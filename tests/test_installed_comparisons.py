"""Small saved comparisons for the beam and feeder examples."""

from unittest import TestCase

from examples._comparison import pair_readings, rank_changes


def _rank(refinements):
    return rank_changes(("control", "installed"), refinements,
                        practical_margin=1.0, numerical_margin=0.25)


class InstalledComparisonTests(TestCase):
    def test_grid_requires_matching_unique_keys(self):
        control = [((135.0, 0.0), -5.0), ((225.0, 0.0), -5.2)]
        for installed, error in (
            ([((135.0, 0.0), -5.3), ((224.0, 0.0), -5.01)], "unmatched"),
            ([control[0], control[0]], "duplicate"),
            ([], "unmatched"),
        ):
            with self.subTest(error=error, installed=installed):
                with self.assertRaisesRegex(ValueError, error):
                    pair_readings({"control": control, "installed": installed})

    def test_complex_readings_and_physical_reversal(self):
        direct, detour = (7.1e6, "direct"), (7.1e6, "detour")
        paired = pair_readings({
            "control": [(direct, 50 + 10j), (detour, 54 + 20j)],
            "installed": [(detour, 55 + 16j), (direct, 52 + 14j)],
        })
        self.assertEqual(paired[direct], (50 + 10j, 52 + 14j, 2 + 4j))
        self.assertEqual(paired[detour][2], 1 - 4j)
        baseline = {key: delta.imag for key, (_, _, delta) in paired.items()}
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
        control = [("build A", 1), ("build B", 0)]
        installed = [("build A", 0), ("build B", 1)]
        self.assertEqual(sum(dict(control).values()), sum(dict(installed).values()))
        pairs = pair_readings({"control": control, "installed": installed})
        improvements = {key: -delta for key, (_, _, delta) in pairs.items()}
        status, witnesses, _ = rank_changes(
            ("control", "installed"), {"mesh": dict.fromkeys(range(3), improvements)},
            practical_margin=0, numerical_margin=0,
        )
        self.assertEqual((status, witnesses), ("physical reversal", ("build A", "build B")))
