"""Integrity and counterexamples for the unrounded, fixed-input comparison."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from compatibility.fortran.build import digest, sha
from compatibility.historical import replay as wire
from compatibility.printed_candidate import rows
from compatibility.trace_1981 import alignment, capture, replay


def table(name):
    data = rows("trace_1981/" + name + ".tsv")
    result = {(r["name"], r.get("program", "nec")): r for r in data}
    if len(data) != len(result):
        raise ValueError("duplicate measurement")
    return result


class Assignment(unittest.TestCase):
    def test_instrumentation_only_writes(self):
        saved = json.loads((capture.HERE / "build.json").read_bytes())
        self.assertEqual(saved["parent_sha256"], digest(capture.PIN))
        self.assertEqual(saved["insertions_after"], sorted(capture.AFTER))
        self.assertEqual(set(saved["executables"]), set(capture.PROGRAMS))
        with self.assertRaises(ValueError):
            capture.instrument("nec", b"wrong source")
        for group in capture.AFTER.values():
            for part in group:
                self.assertTrue(part.startswith(("WRITE(", "&")))
                self.assertLessEqual(len(part) + 6, 72)

    def test_partial_block_order(self):
        with TemporaryDirectory() as name:
            directory = Path(name) / "trace"
            directory.mkdir()
            unit = directory / "fort.86"
            unit.write_text("1 1 2 2 3\n2 3 3 1 3\n")
            basis = b"1 1 2 3 4\n"
            (directory / "fort.89").write_bytes(basis * 2)
            (directory / "fort.90").write_bytes(b"1\n2\n4\n5\n7\n8\n3\n6\n9\n")
            with self.assertRaisesRegex(ValueError, "block walk"):
                alignment.ordered(directory, 3, ())
            aligned, (i, j) = alignment.ordered(directory, 3, (2, 2, 1))
            self.assertEqual(list(i + 3 * j + 1), [1, 2, 4, 5, 7, 8, 3, 6, 9])
            self.assertEqual((aligned / "fort.89").read_bytes(), basis)
            self.assertEqual((aligned / "fort.90").read_text().splitlines(), list("123456789"))

    def test_pivots_swap_only_previous_lower_entries(self):
        a = np.arange(9).reshape(3, 3)
        perm, lu = alignment.unpack(a, [1, 2, 2])
        np.testing.assert_array_equal(perm, [1, 2, 0])
        np.testing.assert_array_equal(lu, [[0, 1, 2], [6, 4, 5], [3, 7, 8]])
        with self.assertRaises(ValueError):
            alignment.unpack(a, [0, 0, 0])

    def test_detect_transpose_without_a_solver(self):
        m = np.array([[4, 2], [1, 3]], dtype="<c16")
        with TemporaryDirectory() as name:
            path = Path(name)
            (path / "fort.84").write_text("1\n2\n")
            (path / "fort.85").write_text("4 0\n2 0\n.25 0\n2.5 0\n")
            self.assertEqual(alignment.factors(path, m, False)["LU_rel"], 0)
            with self.assertRaisesRegex(ValueError, "product"):
                alignment.factors(path, m.T, False)

            def blocks(unit, data):
                marker = (32).to_bytes(4, "little")
                (path / f"fort.{unit}").write_bytes(
                    b"".join(marker + r.tobytes() + marker for r in data)
                )

            (path / "fort.84").write_text("1 1\n2 2\n")
            factors = np.array([[4, 0.5], [1, 2.5]], dtype="<c16")
            blocks(11, m)
            blocks(12, factors)
            blocks(13, factors)
            blocks(14, factors[::-1])
            self.assertEqual(alignment.factors(path, m, True)["LU_rel"], 0)
            blocks(14, factors)
            with self.assertRaisesRegex(ValueError, "reverse"):
                alignment.factors(path, m, True)


class Comparisons(unittest.TestCase):
    def test_inventory_and_prior_arrays(self):
        runs = table("runs")
        self.assertEqual(len(runs), 17)
        same = 0
        for c, pin, prior in replay.examples():
            n, soil = wire.inspect(c.data)
            self.assertIsNone(soil)
            for name in capture.PROGRAMS if wire.blocks(n) else ("nec",):
                r = runs.pop((c.name, name))
                self.assertEqual(r["input_sha256"], sha(c.data))
                self.assertEqual(r["torch_untimed"], pin["candidate_hash"])
                if name == "nec":
                    self.assertEqual(r["native_untimed"], pin["reference_hash"])
                if prior:
                    self.assertEqual(r["torch_arrays"], prior["torch_arrays"])
                    expected = name == "nec-in-core" or not wire.blocks(n)
                    self.assertEqual(r["aligned_units"] == prior["dx_arrays"], expected)
                    self.assertEqual(int(r["dx_native_equal"]), expected)
                    same += int(expected)
                else:
                    self.assertEqual((r["dx_native_equal"], r["dx_torch_equal"]), ("-", "-"))
        self.assertFalse(runs)
        self.assertEqual(same, 12)

    def test_counts_and_controls(self):
        storage = table("storage")
        controls = table("controls")
        stages = table("stages")
        self.assertEqual(storage.keys(), table("runs").keys())
        self.assertEqual(controls.keys(), storage.keys())
        self.assertEqual(stages.keys(), storage.keys())
        for k, v in storage.items():
            disk = v["blocks"] != "-"
            self.assertEqual(v["factor"], "transpose" if disk else "ordinary")
            self.assertLess(float(v["LU_rel"]), 5e-16)
            self.assertGreater(float(v["opposite_rel"]), 0.02)
            self.assertLess(float(controls[k]["x_solve_rel"]), 2.06e-13)
            self.assertLess(float(controls[k]["x_rhs_rel"]), 1e-15)
            self.assertGreater(float(controls[k]["x_matrix_rel"]), 8e-7)
            self.assertGreater(float(stages[k]["abs_dZ_ohm"]), 0)
            self.assertEqual(int(v["direct"]), int(stages[k]["n"]) ** 2)
        for key, expected in dict(
            direct=38029, image=4582, lumped=6768, thin=35402, extended=441
        ).items():
            self.assertEqual(
                sum(int(v[key]) for (_, p), v in storage.items() if p == "nec"), expected
            )

    def test_blocked_discrepancies(self):
        prior = {r["case"]: r for r in rows("historical/results.csv") if r["path"] == "disk"}
        changes = table("capacity")
        self.assertEqual(len(changes), 3)
        for (name, _), row in changes.items():
            self.assertEqual(row["unequal_printed_fields"], prior[name]["expanded_vs_printed"])
            self.assertEqual(int(row["total_gain_diffs"]), 0)
            self.assertGreater(float(row["x_rel"]), 0)
            self.assertLess(float(row["x_rel"]), 1.47e-13)
        self.assertEqual(int(changes["reflector_small", "nec"]["floor_changes"]), 1014)
        self.assertEqual(int(changes["funet-yagi", "nec"]["unequal_printed_fields"]), 0)
