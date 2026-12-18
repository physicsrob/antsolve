"""Execute the public front page as independent copy and paste examples."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import re
import runpy
import shlex
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

import torch

from necneo import __version__
from necneo.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text("utf-8")
DECK, TUNE, LINE = re.findall(r"```python\n(.*?)\n```", README, re.DOTALL)


def example(source):
    env = {}
    with redirect_stdout(StringIO()) as output:
        exec(compile(source, "README.md", "exec"), env)
    return env, output.getvalue().splitlines()


class Readme(unittest.TestCase):
    def test_version(self):
        self.assertIn(f"**{__version__}**", README)
        self.assertIn(f"## {__version__}", (ROOT / "CHANGELOG.md").read_text("utf-8"))

    def test_deck(self):
        env, _ = example(DECK)
        run, result = env["run"], env["result"]
        self.assertEqual((run.solver, result.solver), ("nec2", "nec2"))
        self.assertAlmostEqual(result.impedances[0], 84.816 + 48.009j, delta=0.001)
        (scan,) = result.observations
        self.assertAlmostEqual(scan.pattern.total_db.max(), 2.18, delta=0.005)
        self.assertIn("8.48163E+01 4.80086E+01", run.listing)
        self.assertFalse(run.artifacts)

    def test_newton_and_unused_mesh(self):
        for name, length_mm, residual in (
            ("NEC2", 474.44, 1.16),
            ("Galerkin", 474.01, 0.73),
        ):
            with self.subTest(method=name):
                env, output = example(TUNE.replace("Galerkin", name))
                mesh = env["mesh"]
                self.assertEqual(mesh.segment_count, 21)
                x = env["reactance"](env["length"], mesh)
                self.assertLess(abs(x.item()), 1e-6)
                self.assertEqual(
                    output, [f"{length_mm:.2f} mm", f"{residual:+.2f} Ω on 42 segments"]
                )
                self.assertIn(f"| `{name}()` | {length_mm:.2f} mm | {residual:+.2f} Ω |", README)

    def test_station(self):
        env, _ = example(LINE)
        station = env["station"]
        expected = torch.tensor(
            [567.903 - 1385.557j, 113.996 - 460.916j, 109.936 + 26.948j], dtype=torch.complex128
        )
        self.assertIs(station.wires["line_a"].points[-1], station.wires["left"].points[0])
        torch.testing.assert_close(station.impedance_ohm, expected, atol=0.002, rtol=0.0)

    def test_file_commands(self):
        commands = re.findall(r"^nec-neo .+$", README, re.MULTILINE)
        self.assertEqual(len(commands), 3)
        with TemporaryDirectory() as folder:
            for command in commands:
                with self.subTest(command=command):
                    _, *flags, deck, flag, name = shlex.split(command)
                    self.assertEqual(flag, "-o")
                    output = Path(folder, name)
                    self.assertEqual(main([*flags, str(ROOT / deck), flag, str(output)]), 0)
                    report = output.read_text("ascii")
                    self.assertIn("ANTENNA INPUT PARAMETERS", report)
                    self.assertEqual("GALERKIN" in report.upper(), "galerkin" in flags)

    def test_illustration(self):
        path = ROOT / "docs/figures/dipole.svg"
        svg = runpy.run_path(str(path.with_name("generate_dipole.py")))["figure"]()
        self.assertIn("474.01 mm", ET.fromstring(svg).findtext("{*}desc"))
        self.assertIn("+48.9 Ω", svg)
        self.assertIn("2.14 dBi", svg)
        self.assertEqual(svg, path.read_text(encoding="utf-8"))
