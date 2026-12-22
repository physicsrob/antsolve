"""Installed backend contract, exercised without Fortran or any reference binaries."""

import csv
from io import StringIO
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import numpy as np
import torch

import antsolve
from antsolve.__main__ import main
from antsolve.kernels import Plan
from compatibility.reports import read_report
from compatibility.smoke import check

ROOT = Path(__file__).resolve().parents[1]
HALF = (ROOT / "benchmarks/models/half.nec").read_bytes()
WIRE = "CE\nGW 1 21 0 0 -.25 0 0 .25 .001\nGE\nEX 0 1 11 0 1.0\n"


class BackendTests(unittest.TestCase):
    def test_execute_accepts_a_parsed_program_across_both_methods(self):
        program = antsolve.parse_program(HALF)
        for execute in (antsolve.execute, antsolve.NEC2().execute, antsolve.Galerkin().execute):
            with self.subTest(execute=execute):
                for raw in (HALF, HALF.decode("ascii")):
                    with self.assertRaisesRegex(TypeError, "execute requires a parsed Program"):
                        tuple(execute(raw))
                (result,) = execute(program)
                self.assertEqual(result.frequency_mhz, 299.792458)

    def test_both_profiles_against_the_standalone_smoke_kit(self):
        expected = {}
        path = ROOT / "compatibility/smoke"
        with (path / "expected.csv").open(encoding="ascii") as stream:
            for row in csv.DictReader(stream):
                expected.setdefault(row["case"], []).append(row)
        self.assertEqual(len(expected), 12)
        for dialect, archive in (("free", "nec2dx"), ("fixed-bz", "nec1981")):
            with zipfile.ZipFile(path / (archive + "-smoke.zip")) as z:
                for name, rows in expected.items():
                    with self.subTest(profile=dialect, case=name):
                        deck = z.read(f"decks/{name}.nec")
                        run = antsolve.compat.simulate(deck, dialect=dialect)
                        self.assertEqual(run.program.source, deck)
                        check.compare(rows, run.listing)

    def test_unrounded_data_and_independent_layout(self):
        deck = HALF.replace(b"\n", b"\r\n")
        run = antsolve.compat.simulate(deck)
        self.assertEqual(run.program.source, deck)
        (result,) = run.results
        self.assertEqual(result.frequency_mhz, 299.792458)
        (port,) = result.solution.ports
        self.assertEqual((port.tag, port.segment), (1, 11))
        self.assertAlmostEqual(port.impedance, 84.8163 + 48.0086j, delta=1e-4)
        self.assertEqual(port.current, result.solution.currents[10])
        self.assertAlmostEqual(port.power, result.solution.radiated, places=12)
        self.assertEqual(result.solution.currents.dtype, np.complex128)
        self.assertEqual(result.solution.geometry.length.dtype, np.float64)
        (obs,) = result.observations
        self.assertEqual(obs.values.shape, (3660, 2))
        self.assertEqual(obs.values.dtype, np.complex128)
        self.assertEqual(obs.pattern.total_db[0], -999.99)
        self.assertAlmostEqual(obs.pattern.total_db.max(), 2.18, delta=0.005)
        with patch.object(Plan, "assemble", side_effect=AssertionError("unnecessary solve")):
            free = run.listing
            fixed = run.render(layout="nec1981")
        self.assertIs(free, run.listing)
        self.assertNotEqual(free, fixed)
        self.assertEqual(read_report(free).tables, read_report(fixed).tables)
        with self.assertRaises(ValueError):
            run.render(layout="unknown")

    def test_results_cannot_mutate_live_fields_or_the_report(self):
        deck = WIRE + "XQ\nRP 0 1 1 0 90 0\nEN\n"
        stream = antsolve.compat.execute(antsolve.parse_program(deck))
        first = next(stream)
        geom = first.solution.geometry
        for array in (
            geom.center,
            geom.direction,
            geom.length,
            geom.radius,
            geom.wavelength,
            first.solution.currents,
            first.solution.charge,
        ):
            with self.assertRaises(ValueError):
                array.flat[0] = 0
        with self.assertRaises(ValueError):
            geom.center.setflags(write=True)
        (obs,) = next(stream).observations
        for array in (obs.values, obs.points, obs.pattern.total_db, obs.pattern.sense):
            with self.assertRaises(ValueError):
                array.flat[0] = 0
            with self.assertRaises(ValueError):
                array.setflags(write=True)
        again = antsolve.compat.simulate(deck).results[1].observations[0]
        np.testing.assert_array_equal(obs.values, again.values)

    def test_guide_example_one_and_charge(self):
        for style, dialect in (("fixed", "fixed-bz"), ("free", "free")):
            deck = (ROOT / f"benchmarks/guide/example1_{style}.nec").read_bytes()
            run = antsolve.compat.simulate(deck, dialect=dialect)
            first, second = run.results
            self.assertAlmostEqual(first.impedances[0], 82.6979 + 46.3060j, delta=1e-4)
            self.assertAlmostEqual(second.impedances[0], 92.6979 + 41.9407j, delta=1e-4)
            self.assertEqual(second.observations[0].values.shape, (15, 3))
            self.assertEqual(second.solution.charge.shape, (7,))
            self.assertGreater(second.solution.loss, 0)
            self.assertEqual(
                [table.kind for table in read_report(run.listing).tables],
                [
                    "segment",
                    "frequency",
                    "feed",
                    "current",
                    "power",
                    "feed",
                    "current",
                    "charge",
                    "power",
                    "NE",
                ],
            )

    def test_reuse_lifetime_across_drive_change_observations_and_jobs(self):
        deck = WIRE + "XQ\nEX 0 1 11 0 2.\nXQ\nRP 0 1 1 0 90. 0.\nNX\n" + WIRE + "XQ\nEN\n"
        with patch("torch.linalg.lu_factor", wraps=torch.linalg.lu_factor) as factor:
            run = antsolve.compat.simulate(deck)
        self.assertEqual(factor.call_count, 2)
        a, b, c, d = run.results
        self.assertIs(b.solution, c.solution)
        self.assertIsNot(a.solution, d.solution)
        self.assertEqual(c.execution.job, 1)
        self.assertEqual(d.execution.job, 2)
        self.assertAlmostEqual(b.solution.accepted / a.solution.accepted, 4)
        self.assertAlmostEqual(d.impedances[0], b.impedances[0], places=12)
        self.assertEqual(run.listing.count("MATRIX TIMING"), 2)
        self.assertEqual(run.listing.count("ANTENNA INPUT PARAMETERS"), 3)
        self.assertEqual(run.listing.count("RADIATION PATTERNS"), 1)

    def test_extended_kernel_ground_contact(self):
        # CMWW and NEFLD treat a tilted image like a bend. The earlier
        # mask compared the segment to itself, changing even the sign of X.
        for x, expected in ((0, 23.6083 - 62.7795j), (0.25, 27.4704 - 7.12267j)):
            for side in (-1, 1):
                ends = ("0 0 0", f"{x} 0 .4")[::-side]
                feed = 1 if side == -1 else 7
                deck = f"CE\nGW 1 7 {' '.join(ends)} .003\nGE 1\nGN 1\nFR 0 1 0 0 149.9\nEK\n"
                deck += f"EX 0 1 {feed} 0 1\nNE 0 1 1 1 -.14 -.25 1.08\nEN\n"
                with self.subTest(side=side, x=x):
                    (result,) = antsolve.compat.simulate(deck).results
                    self.assertAlmostEqual(result.impedances[0], expected, delta=0.0001)
                    plan = Plan(result.execution.model)
                    self.assertEqual(bool(plan.ek_ends[side][feed - 1]), x == 0)

    def test_parse_before_solving_even_across_jobs(self):
        deck = WIRE + "XQ\nNX\n" + WIRE + "GN 2 4 0 0 13 .005\nXQ\nEN\n"
        with patch.object(Plan, "assemble", side_effect=AssertionError("solved too soon")):
            with self.assertRaises(antsolve.Unsupported) as caught:
                antsolve.compat.simulate(deck)
        self.assertEqual((caught.exception.line, caught.exception.code), (11, "GN"))

    def test_no_silent_coercion_or_unknown_dialect(self):
        with self.assertRaisesRegex(antsolve.DeckError, "missing EN"):
            antsolve.compat.simulate(WIRE + "XQ\n")
        with self.assertRaisesRegex(antsolve.DeckError, "uppercase"):
            antsolve.parse_program(b"ce\n", dialect="fixed-bz")
        with self.assertRaisesRegex(antsolve.DeckError, "ASCII"):
            antsolve.parse_program(b"CE\n\xff\n")
        with self.assertRaises(ValueError):
            antsolve.parse_program(HALF, dialect="guess")
        with self.assertRaises(TypeError):
            antsolve.parse_program(Path("half.nec"))
        # A 35 micrometre gap qualifies for only the longer segment.
        with self.assertRaisesRegex(antsolve.Unsupported, "segment connection"):
            antsolve.parse_program(
                WIRE.replace("GE", "GW 2 5 0 0 .250035 0 0 .5 .001\nGE") + "XQ\nEN\n"
            )
        with self.assertRaisesRegex(antsolve.DeckError, "network terminal outside geometry"):
            antsolve.parse_program(WIRE + "TL 1 11 2 9 50 .2\nXQ\nEN\n")

    def test_file_protocol_no_overwrite_or_partial_output(self):
        with (
            tempfile.TemporaryDirectory() as folder,
            patch("sys.stderr", new_callable=StringIO) as stderr,
        ):
            path = Path(folder) / "antenna.nec"
            report = Path(folder) / "antenna.out"
            args = [str(path), "-o", str(report)]
            path.write_text(WIRE + "GN 2\nXQ\nEN\n", encoding="ascii")
            self.assertEqual(main(args), 3)
            self.assertIn("unsupported", stderr.getvalue())
            self.assertFalse(report.exists())
            path.write_text(WIRE + "XQ\n", encoding="ascii")
            self.assertEqual(main(args), 1)
            self.assertFalse(report.exists())
            path.write_text(WIRE + "XQ\nEN\n", encoding="ascii")
            self.assertEqual(main(args), 0)
            data = report.read_bytes()
            read_report(data.decode("ascii"))
            self.assertEqual(main(args), 1)
            self.assertEqual(report.read_bytes(), data)
            self.assertEqual(set(path.parent.iterdir()), {path, report})
