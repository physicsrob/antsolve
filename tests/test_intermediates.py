"""Trace integrity, ordering and diagnostic controls. No Fortran compiler required."""

import csv
from dataclasses import replace
import json
import math
import unittest

import numpy as np

from compatibility import frequency
from compatibility.fortran.build import digest, sha
from compatibility.fortran.driver import DX, prepare
from compatibility.intermediates import capture, replay, stages
from compatibility.program import parse_program

HERE = capture.HERE


def table(path):
    with path.open(encoding="ascii") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    index = {(r["name"], r["trial"]): r for r in rows}
    if len(index) != len(rows):
        raise ValueError("duplicate trial")
    return index


class Mapping(unittest.TestCase):
    def test_write_only_instrumentation(self):
        info = json.loads((HERE / "build.json").read_text())
        expected = json.loads(capture.PIN.read_text())
        actual = info["executables"]["nec2dx"]
        original = expected["executables"]["nec2dx"]
        self.assertEqual(info["parent_sha256"], digest(capture.PIN))
        self.assertEqual(info["compiler_sha256"], expected["compiler_sha256"])
        self.assertEqual(actual["flags"], original["flags"])
        self.assertNotEqual(actual["sha256"], original["sha256"])
        self.assertEqual(actual["insertions_after"], sorted(capture.AFTER))
        for group in capture.AFTER.values():
            for line in group:
                self.assertTrue(line.startswith(("WRITE(", "&")))
                self.assertLessEqual(len(line) + 6, 72)
        with self.assertRaises(ValueError):
            capture.instrument(b"unrecorded source\n")

    def test_basis_mapping_and_load_sign(self):
        rows = np.array([[1, 2, 1, 2, 3], [1, 2, 1, 0, -1], [2, 1, 4, 5, 6]])
        b = stages.dense(2, rows)
        np.testing.assert_array_equal(b[:, 0, 1], [2, 2, 2])
        np.testing.assert_array_equal(b[:, 1, 0], [4, 5, 6])
        kernel = np.array([np.eye(2), np.zeros((2, 2)), np.eye(2) * 2])
        np.testing.assert_array_equal(
            stages.compose(kernel, b, np.array([1j, 2])), [[0, 6 - 4j], [-4, 0]]
        )
        for idx in (0, 3, 1.5):
            with self.assertRaises(ValueError):
                stages.dense(2, np.array([[1, idx, 1, 2, 3]]))

    def test_active_cpu_solve_and_projection_units(self):
        data = frequency.source("half")[2].replace(b"RP 0 61 60", b"RP 0 3 1")
        plan, state = stages.candidate(parse_program(data, "free"))
        self.assertEqual(plan.feeds, [10])
        self.assertEqual(state.matrix.dtype, np.complex128)
        self.assertEqual(state.field.shape, (3, 2))
        self.assertLess(max(state.verify(10, 1).values()), 1e-10)
        for bad in (
            replace(state, matrix=state.matrix.T),
            replace(state, abc=state.abc / state.geometry.wavelength),
            replace(state, rhs=-state.rhs),
        ):
            with self.assertRaises(ValueError):
                bad.verify(10, 1)


class SavedComparisons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = table(HERE / "runs.tsv")
        cls.values = table(HERE / "stages.tsv")
        cls.controls = table(HERE / "controls.tsv")

    def test_canonical_and_control_listings(self):
        saved = table(frequency.HERE / "results.tsv")
        prior = {}
        for group in ("study", "public"):
            with (HERE.parent / "evidence" / group / "comparison.csv").open() as stream:
                for row in csv.DictReader(stream):
                    if row["profile"] == "nec2dx" and row["family"] in ("core", "dx"):
                        prior[row["name"]] = row
        self.assertEqual(len(self.runs), 28)
        self.assertEqual(self.runs.keys(), self.values.keys())
        self.assertEqual(self.runs.keys(), self.controls.keys())
        for name in replay.CASES:
            ref = self.runs[name, "original"]
            self.assertEqual(prior[name]["input_sha256"], ref["dx_input"])
            self.assertEqual(prior[name]["candidate_untimed_sha256"], ref["torch_untimed"])
            self.assertEqual(prior[name]["reference_untimed_sha256"], ref["dx_untimed"])
            for label, a, mhz, b in replay.inputs(name):
                r = self.runs[name, label]
                self.assertEqual(prepare(b, DX), (b, None))
                self.assertEqual(
                    (sha(a), sha(b), mhz), (r["torch_input"], r["dx_input"], r["dx_MHz"])
                )
                self.assertEqual(label == "original", a == b)
                if label == "kh10":
                    self.assertIn(replay.KH_CARD, a)
                    self.assertIn(replay.KH_CARD, b)
                else:
                    self.assertEqual(r["torch_arrays"], ref["torch_arrays"])
                if (name, label) in saved:
                    for actor, target in (("torch", "torch"), ("dx", "native")):
                        self.assertEqual(
                            r[actor + "_untimed"], saved[name, label][target + "_untimed_sha256"]
                        )

    def test_solver_and_port_evidence(self):
        for key, row in self.values.items():
            checks = self.controls[key]
            self.assertLess(float(checks["max_check"]), 1e-10)
            self.assertEqual(float(checks["TRIO_TBF_rel"]), 0)
            self.assertLess(float(checks["x_solve_rel"]), 5e-13)
            self.assertLess(float(checks["x_rhs_rel"]), 1e-14)
            self.assertGreater(float(checks["x_matrix_rel"]), 1e-10)
            z = [complex(float(row[s + "_R"]), float(row[s + "_X"])) for s in ("torch", "dx")]
            self.assertTrue(math.isclose(abs(z[0] - z[1]), float(row["abs_dZ_ohm"]), rel_tol=1e-9))
        for name in replay.CASES:
            self.assertGreater(
                float(self.values[name, "original"]["abs_dZ_ohm"]),
                float(self.values[name, "same_lambda"]["abs_dZ_ohm"]),
            )
            if name != "horizontal_g0":
                r = self.controls[name, "original"]
                self.assertAlmostEqual(1e6 * float(r["rE_common_rel"]), 11.44, places=2)
                self.assertLess(float(r["rE_scaled_rel"]), 2.3e-9)

    def test_ground_and_cutoff(self):
        for metric in ("soil_loss_rel", "abs_dZ_ohm"):
            a, b, c = [
                float(self.values["horizontal_g0", trial][metric])
                for trial in ("same_soil", "same_lambda", "reverse_soil")
            ]
            self.assertLess(a, b / 400)
            self.assertLess(b, c)
        cutoff = table(HERE / "cutoff.tsv")
        row = cutoff["funet-yagi", "same_lambda"]
        self.assertEqual((int(row["inner"]), int(row["outer"])), (4513, 6512))
        self.assertGreater(float(row["outer_rel"]), 1e-5)
        self.assertLess(float(row["outer_scaled_rel"]), 2e-9)
        self.assertEqual(int(cutoff["funet-yagi", "kh10"]["outer"]), 0)
        for name in ("funet-yagi", "funet-monopole"):
            a, b = [float(self.values[name, k]["abs_dZ_ohm"]) for k in ("kh10", "same_lambda")]
            self.assertLess(a, b / 100)


if __name__ == "__main__":
    unittest.main()
