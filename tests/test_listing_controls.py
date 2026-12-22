"""Exercise jobs with no field rows, geometry-only output and spherical grids.

Set ANTSOLVE_STUDY to the recovered development tree for the optional replay.
Digests identify the decks and original captures. Every successful comparison
uses the independent report reader and the ordinary engineering criteria.
"""

import csv
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from compatibility.acceptance import compare
from compatibility.contracts import probes
from compatibility.diagnostics.replay import decks
from compatibility.fortran import driver
from compatibility.fortran.build import digest
from compatibility.fortran.pilot import listing_hash
from compatibility.historical.replay import body
from compatibility.surface_reports import read_report
from antsolve import DeckError, Unsupported, parse_program
from antsolve.compat import simulate

WIRE = "CE\nGW 1 7 0 0 -.25 0 0 .25 .001\nGE\n"
PATCH = "CE\nSP 0 1 0 0 0 .1 0 0\nSC 0 0 .1 .1 0\nGE\n"
FEED = "EX 0 1 4 0 1\n"
STUDY = os.environ.get("ANTSOLVE_STUDY")
PLOT_BUILD = os.environ.get("ANTSOLVE_PLOT_BUILD")

# Pinned NEC2DX controls. Each entry gives the cards, plot rows and bytes.
PLOT_CASES = {
    "electric_blank": ("PL 2 2 4 1\nNE\n", 0, 0),
    "magnetic_blank": ("PL 2 2 4 1\nNH 1 2 0 2\n", 0, 0),
    "electric_one": ("PL 2 2 4 1\nNE 0 1 1 1 .1 0 0\n", 1, 183),
    "average_only": ("PL 3 1 0 3\nRP 0 3 2 2 0 0 45 90\n", 0, 0),
    "normalized_only": ("PL 3 1 1 3\nRP 0 3 2 1502 0 0 45 90\n", 0, 0),
    "single_cut": ("PL 3 1 0 3\nRP 0 3 1 2 0 0 45 90\n", 3, 159),
    "average": ("PL 3 1 0 3\nRP 0 3 2 1 0 0 45 90\n", 6, 318),
}


def _plot_decks():
    cases = {
        name: (WIRE + FEED + cards + "EN\n").encode("ascii")
        for name, (cards, _, _) in PLOT_CASES.items()
    }
    key = probes.sha(b"".join(k.encode() + b"\0" + data for k, data in cases.items()))
    if key != "40e66c6f73c001a82ce37b9c35c015bae9b5f63b95467e530f8f14940f56bd08":
        raise driver.Guarded("review the plot controls before running NEC2DX")
    return cases


class ListingControls(unittest.TestCase):
    def test_geometry_only_and_geometry_file_without_a_matrix(self):
        deck = WIRE.replace("GE", "GE 0 1") + "NX\n" + PATCH + "EN\n"
        with patch("antsolve.backend.prepare", side_effect=AssertionError("unrequested solve")):
            run = simulate(deck)
            self.assertEqual(run.actions, ())
            self.assertEqual(len(run.artifacts["fort.8"].splitlines()), 7)
            self.assertNotIn("FREQUENCY=", run.listing)
            self.assertNotIn("MATRIX TIMING", run.listing)
        report = read_report(run.listing)
        self.assertEqual(report.geometry_only_jobs, {1, 2})
        self.assertEqual([(t.job, t.kind) for t in report.tables], [(1, "segment"), (2, "patch")])
        score = compare(
            run.listing,
            run.listing,
            deck=run.program.source,
            reference_files=run.artifacts,
            candidate_files=run.artifacts,
        )
        self.assertTrue(score.passed, score.note)

    def test_jobs_without_a_solve_do_not_shift_later_drives(self):
        deck = PATCH + "NX\n" + WIRE + FEED + "XQ\nNX\n" + WIRE + "EN\n"
        run = simulate(deck)
        (result,) = run.results
        self.assertEqual(result.execution.job, 2)
        self.assertEqual([m.n for m in run.program.structures], [0, 7, 7])
        self.assertIs(run.program.structures[1].wires, result.execution.model.wires)
        self.assertEqual(read_report(run.listing).geometry_only_jobs, {1, 3})
        self.assertTrue(compare(run.listing, run.listing).passed)
        for bad in ("CE\nGE\nEN\n", WIRE + "NX\n", WIRE + "XQ\nEN\n", WIRE + "EN\nEN\n"):
            with self.subTest(bad=bad), self.assertRaises(DeckError):
                parse_program(bad)
        invalid = simulate(WIRE + "EN\n").listing.replace("   EN ", "   XQ ")
        self.assertFalse(compare(invalid, invalid).passed)

    def test_declaration_limits_apply_even_without_a_trigger(self):
        for name in ("load31", "mixed31"):
            data = dict(decks())[name]
            with self.subTest(name=name), self.assertRaisesRegex(Unsupported, "exceeds 30"):
                parse_program(data, dialect="fixed-bz")
            lines = data.splitlines(keepends=True)
            limit = b"".join(lines[:-2] + lines[-1:])
            self.assertEqual(parse_program(limit, dialect="fixed-bz").executions, ())
        load = "LD 4 1 4 4 10\n"
        self.assertEqual(parse_program(WIRE + load * 31 + "EN\n").executions, ())

    def test_spherical_near_fields_retain_xyz_and_fast_radius(self):
        angles = "1 2 2 2 .3 15 45 .1 10 15"
        run = simulate(WIRE + FEED + f"NE {angles}\nNH {angles}\nEN\n")
        expected = [
            (r * math.sin(t) * math.cos(p), r * math.sin(t) * math.sin(p), r * math.cos(t))
            for t in map(math.radians, (45, 60))
            for p in map(math.radians, (15, 25))
            for r in (0.3, 0.4)
        ]
        for kind, result in zip(("NE", "NH"), run.results, strict=True):
            (obs,) = result.observations
            self.assertEqual((obs.grid.kind, obs.grid.mode), (kind, 1))
            np.testing.assert_allclose(obs.points, expected, rtol=1e-10)
            point = " ".join(map(str, expected[0]))
            cart = simulate(WIRE + FEED + f"{kind} 0 1 1 1 {point}\nEN\n")
            np.testing.assert_allclose(
                obs.values[0], cart.results[0].observations[0].values[0], rtol=1e-9
            )
        self.assertTrue(compare(run.listing, run.listing).passed)

    def test_empty_near_headers_require_zero_counts(self):
        run = simulate(WIRE + FEED + "NE\nNH 1 2 0 2\nEN\n")
        self.assertIs(run.results[0].solution, run.results[1].solution)
        for result in run.results:
            (obs,) = result.observations
            self.assertEqual(obs.points.shape, (0, 3))
            self.assertEqual(obs.values.shape, (0, 3))
        self.assertTrue(compare(run.listing, run.listing).passed)
        tables = [t for t in read_report(run.listing).tables if t.kind in ("NE", "NH")]
        self.assertEqual(
            [(t.kind, t.rows, t.width) for t in tables], [("NE", (), 0), ("NH", (), 0)]
        )
        with self.assertRaises(ValueError):
            read_report(run.listing.replace("NH   1     2     0", "NH   1     2     1"))
        with self.assertRaises(DeckError):
            parse_program(WIRE + FEED + "NE 0 1 -1 1\nEN\n")

    def test_average_only_retains_samples_and_requires_an_average(self):
        deck = WIRE + FEED + "RP 0 3 2 2 0 0 45 90\nEN\n"
        run = simulate(deck)
        (obs,) = run.results[0].observations
        self.assertEqual(obs.values.shape, (6, 2))
        self.assertAlmostEqual(obs.pattern.average_gain, 0.971059, places=6)
        rp, avg = read_report(run.listing).tables[-2:]
        self.assertEqual((rp.kind, rp.rows, avg.kind), ("RP", (), "average"))
        self.assertEqual(avg.rows, ((0.971059, 0.5),))
        score = compare(run.listing, run.listing)
        self.assertTrue(score.passed, score.note)
        self.assertIn("average_gain", score.worst)
        altered = run.listing.replace("9.71059E-01", "9.81059E-01")
        self.assertFalse(compare(run.listing, altered).passed)
        with self.assertRaises(ValueError):
            read_report(run.listing.replace("AVERAGE POWER GAIN", ""))
        cut = simulate(deck.replace("3 2 2", "3 1 2"))
        self.assertNotIn("AVERAGE POWER GAIN", cut.listing)
        self.assertEqual(len(read_report(cut.listing).tables[-1].rows), 3)
        normalized = simulate(deck.replace("3 2 2", "3 2 1502"))
        self.assertEqual(len(read_report(normalized.listing).tables[-1].rows), 6)

    def test_plot_output_with_and_without_printed_samples(self):
        for name, data in _plot_decks().items():
            with self.subTest(name=name):
                run = simulate(data)
                _, rows, size = PLOT_CASES[name]
                self.assertEqual(set(run.artifacts), {"PLTDAT.NEC"})
                blob = run.artifacts["PLTDAT.NEC"]
                self.assertEqual((len(blob.splitlines()), len(blob)), (rows, size))
                if not rows:
                    score = compare(
                        run.listing,
                        run.listing,
                        deck=data,
                        reference_files={"PLTDAT.NEC": b""},
                        candidate_files=run.artifacts,
                    )
                    self.assertTrue(score.passed, score.note)

    @unittest.skipUnless(PLOT_BUILD, "requires the pinned NEC2DX executable")
    def test_native_plot_controls(self):
        exe = (Path(PLOT_BUILD) / "nec2dx").resolve()
        manifest = Path(driver.__file__).with_name("build.json")
        pin = json.loads(manifest.read_text("ascii"))["executables"]["nec2dx"]
        if digest(exe) != pin["sha256"]:
            raise driver.Guarded("unexpected NEC2DX executable")
        for name, data in _plot_decks().items():
            with self.subTest(name=name), TemporaryDirectory() as folder:
                work = Path(folder)
                (work / "case.nec").write_bytes(data)
                driver.invoke(exe, driver.INPUT, work, timeout=5)
                self.assertEqual((work / "nec2dx.stderr").read_bytes(), b"")
                listing = (work / "case.out").read_text("ascii")
                files = {
                    f.name: f.read_bytes()
                    for f in work.iterdir()
                    if f.name
                    not in (
                        "case.nec",
                        "case.out",
                        "nec2dx.stdin",
                        "nec2dx.stderr",
                        "nec2dx.stdout",
                        "nec2dx.status",
                    )
                }
                run = simulate(data)
                score = compare(
                    listing,
                    run.listing,
                    deck=data,
                    reference_files=files,
                    candidate_files=run.artifacts,
                )
                self.assertTrue(score.passed, score.note)

    def test_normalized_capacity_follows_dialect(self):
        fixed = (
            "CE\nGW  1    7     -0.25        0.        0.      0.25        0.        0.     0.001\n"
            "GE\nEX  0    1    4    0        1.\n"
            "RP  0 1201    1 1500       70.        0.      0.01\nEN\n"
        )
        with self.assertRaisesRegex(Unsupported, "1200"):
            parse_program(fixed, dialect="fixed-bz")
        parse_program(fixed.replace("1201", "1200"), dialect="fixed-bz")
        deck = WIRE + FEED + "RP 0 20000 1 1500 20 0 .001\nEN\n"
        parse_program(deck)
        with self.assertRaisesRegex(Unsupported, "20000"):
            parse_program(deck.replace("20000", "20001"))

    def test_incident_default_frequency_and_grid_must_match_echo(self):
        deck = WIRE + "EX 2 1 1 0 45 0 15 0 0 .5\nNE 1 2 2 2 .3 15 45 .1 10 15\nEN\n"
        run = simulate(deck)
        self.assertTrue(compare(run.listing, run.listing).passed)
        for old, new in (("2.9980E+02 MHZ", "2.9000E+02 MHZ"), ("0.2049", "0.2149")):
            self.assertIn(old, run.listing)
            with self.assertRaises(ValueError):
                read_report(run.listing.replace(old, new))


def _rows(name):
    with (Path(probes.__file__).parents[1] / name).open(encoding="ascii") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@unittest.skipUnless(STUDY, "needs the archived development captures")
class CapturedListings(unittest.TestCase):
    def check_case(self, folder, dialect, pin, digest=listing_hash):
        fixed = dialect == "fixed-bz"
        root = Path(STUDY) / folder
        data = (root / ("nec.stdin" if fixed else "case.nec")).read_bytes()
        text = (root / ("nec.stdout" if fixed else "case.out")).read_text("ascii")
        self.assertEqual(probes.sha(data), pin["input_sha256"])
        self.assertEqual(digest(text), pin.get("listing_sha256", pin.get("body_sha256")))
        run = simulate(data, dialect=dialect)
        score = compare(
            text, run.listing, deck=data, reference_files={}, candidate_files=run.artifacts
        )
        self.assertTrue(score.passed, score.note)

    def test_ordinary_controls(self):
        names = (
            "no_action",
            "chain",
            "copy_all",
            "copy_one",
            "copy_pair",
            "ellipse2",
            "ellipse3",
            "near_blank",
            "ne_sphere",
            "nh_sphere",
            "average_only",
        )
        pins = {r["case"]: r for r in _rows("contracts/probes.tsv") if r["profile"] == "nec2dx"}
        for name in names:
            with self.subTest(name=name):
                self.check_case(
                    f"contracts/nec2dx/{name}",
                    "free",
                    pins[name],
                    lambda text: probes.sha(probes.normalized(text)),
                )
        (sc,) = (
            r
            for r in _rows("printed/evidence/probes.tsv")
            if r["program"] == "nec" and r["name"] == "sc"
        )
        self.check_case("printed-guide/runs/nec/sc", "fixed-bz", sc)
        (rp,) = (
            r
            for r in _rows("limits/results.tsv")
            if r["program"] == "nec2dx" and r["case"] == "rp1201"
        )
        self.check_case("limits/nec2dx/rp1201", "free", rp)

    def test_fixed_geometry_only(self):
        # The asymmetric short-first junction remains explicitly unsupported.
        cases = [
            r
            for r in _rows("joins/results.tsv")
            if r["outcome"] == "geometry" and r["case"] != "short-first"
        ]
        self.assertEqual(len(cases), 27)
        for pin in cases:
            with self.subTest(name=pin["case"]):
                self.check_case(
                    f"joins/runs/{pin['case']}/nec",
                    "fixed-bz",
                    pin,
                    lambda text: probes.sha(body(text).encode("ascii")),
                )
