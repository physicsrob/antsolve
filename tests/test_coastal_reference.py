"""Offline checks for the development-only reference study."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from compatibility.acceptance import Comparison, capture, reserve
from compatibility.diagnostics import coastal_reference as study


class CoastalStudy(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        build = Path(temp.name) / ".build"
        self.archive = build / "archive"
        self.args = self.archive, build, build / "study"
        self.archive.mkdir(parents=True)
        (self.archive / "settings.json").write_bytes(capture._settings())
        builds = dict(fixed="a" * 64, free="b" * 64)
        info = self.archive / "run.json"
        info.write_bytes(reserve.encode(dict(builds=builds)))
        pins = {}
        for p, name in (("fixed", "fort.21"), ("free", "SOM2D.NEC")):
            pair = self.archive / "captures" / study.MODEL / p
            table = self.archive / "raw" / study.MODEL / p / "table"
            candidate = pair / "candidate"
            (candidate / "effects").mkdir(parents=True)
            (pair / "reference").mkdir()
            table.mkdir(parents=True)
            (pair / "reference" / "capture-error").write_bytes(b"SOMNEC generation failed")
            (candidate / "stderr").write_bytes(b"")
            (table / "stderr").write_bytes(study.NOTICE)
            (table / "stdout").write_bytes(b"")
            for folder in (table, candidate):
                (folder / "status").write_bytes(b"0\n")
            files = (candidate / "input.nec", candidate / "listing.out", table / name)
            for file in files:
                file.write_bytes(f"{p} {file.name}".encode())
            pins[p] = tuple(capture._digest(f) for f in files)
        for mock in (
            patch.object(study, "PINS", pins),
            patch.object(study, "RUN_SHA256", capture._digest(info)),
            patch.object(reserve, "build_hashes", return_value=builds),
            patch.object(capture, "_check_table"),
        ):
            mock.start()
            self.addCleanup(mock.stop)

    def test_both_profiles_verified_before_launch(self):
        with patch.object(capture, "_invoke") as launch:
            for name in ("input.nec", "listing.out", "SOM2D.NEC", "stderr", "stdout"):
                for f in self.archive.rglob(name):
                    before = f.read_bytes()
                    f.write_bytes(before + b"NO CONVERGENCE")
                    with self.subTest(file=f), self.assertRaises(ValueError):
                        study.run(*self.args)
                    f.write_bytes(before)
            with self.assertRaises(ValueError):
                study.run(*self.args[:2], self.archive / "nested")
            launch.assert_not_called()
        self.assertFalse(self.args[-1].exists())

    def test_no_retry_and_no_hidden_warnings_or_nonfinite_values(self):
        def native(work, args, stdin):
            self.assertEqual(len(args), 1)
            self.assertIn(args[0].name, {"nec", "nec2dx"})
            fixed = args[0].name == "nec"
            grid = "fort.21" if fixed else "SOM2D.NEC"
            self.assertTrue((work / grid).exists())
            (work / "status").write_bytes(b"0\n")
            (work / "stderr").write_bytes(b"warning" if fixed else b"")
            (work / ("stdout" if fixed else "case.out")).write_bytes(
                b"fine" if fixed else b"heading\n  NaN +Infinity\n"
            )
            return "0"

        with (
            patch.object(capture, "_invoke", side_effect=native) as launch,
            patch.object(study, "compare", return_value=Comparison(True, True, True, effects=True)),
        ):
            results = study.run(*self.args)
            with self.assertRaises(FileExistsError):
                study.run(*self.args)
            self.assertEqual(launch.call_count, 2)
        self.assertEqual(results["fixed"]["stderr"], "warning")
        self.assertEqual(results["free"]["nonfinite_lines"], [2])
        self.assertFalse(any(r["clean_match"] for r in results.values()))
