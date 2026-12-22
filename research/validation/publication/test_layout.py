"""Regressions for the rules printed on both overview pages."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

from .bundle import PDFS, TABLES, overview_rows, package
from .layout import mae, render, score, series
from .version import checkout_for


def winners(row):
    return [i for i, (text, cls) in enumerate(row) if cls == "win" and text.startswith("<b>")]


class ReportTables(unittest.TestCase):
    def test_frequency_and_cut_answer_different_questions(self):
        from . import tuning
        from .data import metrics

        rod = tuning.specimens[0]
        f = tuning.frequency_row(rod)
        length = tuning.cut_row(rod)
        self.assertEqual(f[:2], [("74", "lab l"), ("886.73", "meas")])
        self.assertEqual(length[:2], [("886.73", "lab l"), ("74", "meas")])
        self.assertEqual([f[-1][0], length[-1][0]], ["917.40", "76.84"])
        rows = [r for r in overview_rows(metrics()) if r["catalog_page"] in (25, 26)]
        self.assertEqual([r["statistic"] for r in rows], ["MAPE"] * 3 + ["MAE"] * 6)

    def test_download_ranks_only_comparable_errors_at_printed_precision(self):
        spec = [
            (2, "Example", "Error", 1, [0.122, 0.121, 0.09], 2, "__C"),
            (3, "Only one", "Error", 2, [0.045, None, None], 2, ""),
        ]
        a, b, c, d, e, f = overview_rows(spec)
        self.assertEqual([a["lowest_displayed_error"], b["lowest_displayed_error"]], [1, 1])
        self.assertNotEqual(a["error"], b["error"])
        self.assertEqual(a["displayed_error"], b["displayed_error"])
        self.assertEqual(c["role"], "omitted material")
        self.assertEqual(e["role"], "absent")
        self.assertTrue(all(r["lowest_displayed_error"] is None for r in (c, d, e, f)))

    def test_bundle_contains_only_named_files_and_a_checksum_for_each(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "catalog.raw.pdf").write_bytes(b"exclude")
            for name in list(PDFS.values()) + [v + ".csv" for v in TABLES.values()]:
                (root / name).write_bytes(name.encode())
            archive = package(root)
            saved = archive.read_bytes()
            with ZipFile(archive) as z:
                self.assertNotIn("catalog.raw.pdf", z.namelist())
                lines = z.read("SHA256SUMS").decode().splitlines()
                expected = dict(reversed(row.split("  ")) for row in lines)
                self.assertEqual(set(expected), set(z.namelist()) - {"SHA256SUMS"})
                for name, digest in expected.items():
                    self.assertEqual(sha256(z.read(name)).hexdigest(), digest)
            self.assertEqual(package(root).read_bytes(), saved)
            (root / "overview.csv").unlink()
            with self.assertRaises(FileNotFoundError):
                package(root)
            self.assertEqual(archive.read_bytes(), saved)

    def test_snapshot_with_an_empty_git_directory(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            git = root / ".git"
            git.mkdir()
            self.assertIsNone(checkout_for(root))
            nested = root / ".worktrees" / "main"
            (nested / ".git").mkdir(parents=True)
            (nested / ".git" / "HEAD").touch()
            self.assertEqual(checkout_for(root), nested)
            (git / "HEAD").touch()
            self.assertEqual(checkout_for(root), root)
            linked = root / "linked"
            linked.mkdir()
            (linked / ".git").write_text("gitdir: ../.git/worktrees/linked\n")
            self.assertEqual(checkout_for(linked), linked)

    def test_controls_and_missing_values(self):
        row = series("Insulated", [5, 5, 4.7, 5.4], mark="C__")
        self.assertEqual(winners(row), [3])
        self.assertEqual(row[2], ("5.00<sup>c</sup>", "control"))
        self.assertEqual(winners(series("Block", [5, 5, None, 4.7], mark="C__")), [])
        self.assertEqual(winners(score("Unavailable", [None, None, None])), [])

    def test_ties_at_the_precision_of_the_table(self):
        self.assertEqual(winners(score("Gain", [0.271, 0.266, 0.288])), [1, 2])
        self.assertEqual(winners(series("B", [0.001, 0.004, -0.004, 0.01])), [2, 3])
        self.assertEqual(render(-0.004, 2, sign=True), "0.00")
        self.assertEqual(render(-0.005, 2), "−0.01")

    def test_bounds(self):
        row = score("Cross-polar", [None, None, 0.21, 0.31], mark="__LL")
        self.assertEqual(row[-1], ("≥ 0.31", "bound"))
        self.assertFalse(winners(row))
        row = series("Saturated scale", [7, 6, 7.8], no_rank=True, prefix="≥ ")
        self.assertEqual(row[1], ("≥ 7.00", "meas"))
        self.assertFalse(winners(row))

    def test_complex_errors_use_both_components(self):
        row = series("Z", [42 - 1j, 42 + 5j, 45 - 5j, 37 - 1j])
        self.assertEqual(winners(row), [3, 4])
        observations = [
            dict(measured_re="42", measured_im="-1", z_re="45", z_im="-5"),
            dict(measured_re="10", measured_im="3", z_re="10", z_im="3"),
        ]
        self.assertEqual(mae(observations, ["z"]), [2.5])
        self.assertAlmostEqual(mae(observations, ["z"], rms=True)[0], (25 / 2) ** 0.5)

    def test_do_not_silently_drop_a_comparator(self):
        for mark in ["C", "T__", "C___"]:
            with self.subTest(mark=mark), self.assertRaises(ValueError):
                series("Bad legend", [1, 2, 3, 4], mark=mark)


if __name__ == "__main__":
    unittest.main()
