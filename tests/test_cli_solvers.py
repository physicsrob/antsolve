"""Exercise the file runner with only the installed package and small local decks."""

from io import BytesIO, StringIO, TextIOWrapper
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from antsolve import simulate
from antsolve.__main__ import main
from antsolve.files import write_outputs
from antsolve.solvers import NEC2, Galerkin

# The same bytes describe a seven-segment dipole in both input dialects.
WIRE = (
    b"CE Dipole\n"
    b"GW  1    7        0.        0.      -.25        0.        0.       .25      .001\n"
    b"GE\nFR  0    1    0    0     299.8\n"
)
EX = b"EX  0    1    4    0        1.\n"
SAVE = WIRE + b"WG\nEN\n"
READ = b"CE Restart\nGF\nGE\n" + EX + b"XQ\nEN\n"
SWEEP = WIRE.split(b"GE\n")[0] + b"GE 0 1\nFR 0 3 0 0 290 5\n" + EX + b"PL 1 1\nXQ\nEN\n"


def _invoke(*args, data=b"", sink=None):
    output = sink if sink is not None else BytesIO()
    with (
        TextIOWrapper(BytesIO(data), encoding="ascii") as stdin,
        TextIOWrapper(output, encoding="ascii", write_through=True) as stdout,
        patch("sys.stdin", stdin),
        patch("sys.stdout", stdout),
        patch("sys.stderr", new_callable=StringIO) as stderr,
    ):
        try:
            status = main([str(arg) for arg in args])
        except SystemExit as exc:  # argparse reports invalid syntax before opening any files.
            status = exc.code
        return status, stdout.buffer.getvalue(), stderr.getvalue()


def _untimed(data):
    timers = (b"FILL=", b"RUN TIME =", b"CP TIME TAKEN FOR FACTORIZATION")
    return b"".join(
        row for row in data.splitlines(keepends=True) if not row.lstrip().startswith(timers)
    )


class SolverCLI(unittest.TestCase):
    def test_missing_output_directory_cannot_become_a_report_file(self):
        with TemporaryDirectory() as folder:
            target = str(Path(folder) / "reports")
            for suffix in (os.sep, os.sep + ".", os.sep + ".."):
                with self.subTest(suffix=suffix):
                    code, report, error = _invoke("-", "-o", target + suffix, data=SWEEP)
                    self.assertEqual((code, report), (2, b""))
                    self.assertIn("file name", error)
                    self.assertFalse(list(Path(folder).iterdir()))

    def test_stdin_sweep_and_plot_files_match_python(self):
        historical = NEC2().simulate(SWEEP)
        for options, expected in (
            ((), simulate(SWEEP)),
            (("--solver", "default"), Galerkin().simulate(SWEEP)),
            (("--compat",), historical),
            (("--solver", "nec2", "--subdivisions", 1), historical),
            (("--subdivisions", 2), Galerkin().simulate(SWEEP, subdivisions=2)),
            (("--compat", "--subdivisions", 2), NEC2().simulate(SWEEP, subdivisions=2)),
            (("--solver", "galerkin"), Galerkin().simulate(SWEEP)),
            (
                ("--solver", "galerkin", "--subdivisions", 2),
                Galerkin().simulate(SWEEP, subdivisions=2),
            ),
        ):
            with self.subTest(args=options), TemporaryDirectory() as folder:
                code, report, error = _invoke(*options, "--artifact-dir", folder, "-", data=SWEEP)
                self.assertEqual((code, error), (0, ""))
                self.assertEqual(_untimed(report), _untimed(expected.listing.encode("ascii")))
                files = {p.name: p.read_bytes() for p in Path(folder).iterdir()}
                self.assertEqual(files, expected.artifacts)
                self.assertEqual(set(files), {"fort.8", "PLTDAT.NEC"})

    def test_geometry_only_deck_keeps_the_requested_method(self):
        data = WIRE + b"EN\n"
        code, report, error = _invoke("--solver", "galerkin", "-", data=data)
        self.assertEqual((code, error), (0, ""))
        self.assertIn(b"default", report.lower())
        self.assertEqual(
            _untimed(report), _untimed(Galerkin().simulate(data).listing.encode("ascii"))
        )

    def test_save_then_restart_in_another_call_preserves_file_and_layout(self):
        for method, parts in ((NEC2(), 1), (NEC2(), 2), (Galerkin(), 2)):
            for dialect, layout, name in (
                ("free", "nec1981", "NGF2D.NEC"),
                ("fixed-bz", "nec2d", "fort.20"),
            ):
                options = (
                    "--solver",
                    method.name,
                    "--subdivisions",
                    parts,
                    "--dialect",
                    dialect,
                    "--layout",
                    layout,
                )
                with self.subTest(args=options), TemporaryDirectory() as folder:
                    path = Path(folder)
                    deck, report, saved = path / "a.nec", path / "save.out", path / name
                    deck.write_bytes(SAVE)
                    self.assertEqual(_invoke(*options, deck, "-o", report), (0, b"", ""))
                    kwargs = dict(dialect=dialect, layout=layout, subdivisions=parts)
                    expected = method.simulate(SAVE, **kwargs)
                    self.assertEqual(
                        _untimed(report.read_bytes()), _untimed(expected.listing.encode("ascii"))
                    )
                    self.assertEqual(saved.read_bytes(), expected.artifacts[name])
                    green = method.read_green(saved.read_bytes(), dialect=dialect)
                    self.assertEqual(green.native, method.name == "nec2" and parts == 1)
                    code, output, error = _invoke(*options, "--green-file", saved, "-", data=READ)
                    self.assertEqual((code, error), (0, ""))
                    restart = method.simulate(READ, green=green, **kwargs)
                    self.assertEqual(_untimed(output), _untimed(restart.listing.encode("ascii")))
                    self.assertEqual(set(path.iterdir()), {deck, report, saved})

    def test_wrong_method_cuts_or_dialect_publish_nothing(self):
        files = {
            "native": NEC2().simulate(SAVE).artifacts["NGF2D.NEC"],
            "refined": NEC2().simulate(SAVE, subdivisions=2).artifacts["NGF2D.NEC"],
            "integrated": Galerkin().simulate(SAVE, subdivisions=2).artifacts["NGF2D.NEC"],
        }
        for name, options, status, reason in (
            ("native", ("--solver", "galerkin"), 1, "cannot import"),
            ("integrated", ("--compat", "--subdivisions", 2), 1, "cannot import"),
            ("integrated", ("--solver", "galerkin"), 3, "saved mesh"),
            ("refined", ("--compat",), 3, "native saved factors"),
            ("refined", ("--compat", "--subdivisions", 3), 3, "saved mesh"),
            ("native", ("--compat", "--subdivisions", 2), 3, "saved mesh"),
            ("native", ("--compat", "--dialect", "fixed-bz"), 1, "dialect"),
        ):
            with self.subTest(file=name, args=options), TemporaryDirectory() as folder:
                saved = Path(folder) / "source.ngf"
                saved.write_bytes(files[name])
                code, output, error = _invoke(
                    *options, "--green-file", saved, "-", "-o", saved.with_suffix(".out"), data=READ
                )
                self.assertEqual((code, output), (status, b""))
                self.assertIn(reason, error)
                self.assertEqual(list(Path(folder).iterdir()), [saved])
                self.assertEqual(saved.read_bytes(), files[name])

    def test_internal_restart_and_file_collision_before_stdout(self):
        data = SAVE.replace(b"EN\n", b"NX\n") + READ
        expected = Galerkin().simulate(data, subdivisions=2)
        with TemporaryDirectory() as folder:
            options = ("--solver", "galerkin", "--subdivisions", 2, "--artifact-dir", folder, "-")
            code, report, error = _invoke(*options, data=data)
            self.assertEqual((code, error), (0, ""))
            self.assertEqual(_untimed(report), _untimed(expected.listing.encode("ascii")))
            saved = Path(folder) / "NGF2D.NEC"
            self.assertEqual(saved.read_bytes(), expected.artifacts[saved.name])
            code, report, error = _invoke(*options, data=data)
            self.assertEqual((code, report), (1, b""))
            self.assertIn(saved.name, error)
            self.assertEqual(list(Path(folder).iterdir()), [saved])
            self.assertEqual(saved.read_bytes(), expected.artifacts[saved.name])

    def test_interrupted_solver_discards_staged_output(self):
        execute = Galerkin.execute

        def interrupted(method, program, **options):
            yield next(execute(method, program, **options))
            raise ArithmeticError("interrupted sweep")

        with (
            TemporaryDirectory() as folder,
            patch.object(Galerkin, "execute", interrupted),
            patch("antsolve.__main__.write_outputs", wraps=write_outputs) as write,
        ):
            result = _invoke("--solver", "galerkin", "--artifact-dir", folder, "-", data=SWEEP)
            # The file adapter must have started consuming the iterator before it failed.
            write.assert_called_once()
            self.assertEqual(result, (1, b"", "antsolve: interrupted sweep\n"))
            self.assertEqual(list(Path(folder).iterdir()), [])

    def test_closed_pipe_returns_file_error_even_for_a_buffered_report(self):
        # A short WG listing fits in Python's stdout buffer. A late flush
        # at interpreter shutdown would bypass main and change the status.
        for method, deck in (("nec2", SAVE), ("galerkin", SWEEP)):
            with self.subTest(method=method), TemporaryDirectory() as folder:
                directory = Path(folder)
                log = directory / "job.err"
                reader, writer = os.pipe()
                os.close(reader)
                args = ["--solver", method, "--artifact-dir", folder, "-"]
                with os.fdopen(writer, "wb") as pipe, log.open("wb") as errors:
                    result = subprocess.run(
                        [sys.executable, "-m", "antsolve", *args],
                        cwd=Path(__file__).resolve().parents[1],
                        input=deck,
                        stdout=pipe,
                        stderr=errors,
                    )
                message = log.read_bytes()
                self.assertEqual(result.returncode, 1, message)
                self.assertTrue(message.startswith(b"antsolve: "), message)
                self.assertEqual(len(message.splitlines()), 1, message)
                self.assertEqual(list(directory.iterdir()), [log])

    def test_partial_write_failure_leaves_replaced_side_file_alone(self):
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            plot = directory / "PLTDAT.NEC"

            class ReaderStops(BytesIO):
                def write(self, data):
                    if self.tell():
                        raise BrokenPipeError("reader stopped")
                    plot.unlink()
                    plot.write_bytes(b"replacement")
                    return super().write(data[:100])

            code, report, error = _invoke(
                "--artifact-dir", folder, "-", data=SWEEP, sink=ReaderStops()
            )
            self.assertEqual((code, error), (1, "antsolve: reader stopped\n"))
            self.assertEqual(len(report), 100)
            self.assertEqual(list(directory.iterdir()), [plot])
            self.assertEqual(plot.read_bytes(), b"replacement")

    def test_invalid_method_or_count_is_a_usage_error(self):
        for flag, value in (
            ("--solver", "unknown"),
            ("--subdivisions", 0),
            ("--subdivisions", -1),
            ("--subdivisions", "1.5"),
        ):
            with self.subTest(flag=flag, value=value):
                code, output, error = _invoke(flag, value, "-")
                self.assertEqual((code, output), (2, b""))
                self.assertIn(flag, error)
