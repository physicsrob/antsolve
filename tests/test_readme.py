"""Execute both independent examples from the front page and verify the plotted results."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import re
import runpy
import shlex
from tempfile import TemporaryDirectory
import unittest
import xml.etree.ElementTree as ET

import torch

from necneo import NEC2, __version__
from necneo.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text("utf-8")
DECK, DESIGN, GRADIENT = re.findall(r"```python\n(.*?)\n```", README, re.DOTALL)
VERTICAL, IMPEDANCES = re.findall(r"```text\n(.*?)\n```", README, re.DOTALL)


def example(source):
    env = {}
    with redirect_stdout(StringIO()) as output:
        exec(compile(source, "README.md", "exec"), env)
    return env, output.getvalue().splitlines()


class Readme(unittest.TestCase):
    def test_version(self):
        self.assertIn(f"**{__version__}**", README)
        self.assertIn(f"## {__version__}", (ROOT / "CHANGELOG.md").read_text("utf-8"))

    def test_vertical(self):
        path = ROOT / "examples/vertical.nec"
        self.assertEqual(path.read_bytes(), (VERTICAL + "\n").encode("ascii"))
        previous = Path.cwd()
        try:
            os.chdir(ROOT)
            env, lines = example(DECK)
        finally:
            os.chdir(previous)
        self.assertEqual(lines, IMPEDANCES.splitlines())
        run = env["run"]
        self.assertEqual(run.solver, "nec2")
        self.assertEqual([r.frequency_mhz for r in run.results], [144, 146, 148])
        self.assertEqual(sum(r.observations[0].pattern.total_db.size for r in run.results), 273)
        self.assertIn("ANTENNA INPUT PARAMETERS", run.listing)
        self.assertFalse(run.artifacts)

    def test_height_changes_both_gain_and_elevation(self):
        env, lines = example(DESIGN)
        self.assertEqual(lines, ["6 m   0.2 dBi", "12 m   6.3 dBi"])
        self.assertEqual(env["mesh"].segment_count, 41)
        angles = torch.linspace(0, 90, 901, dtype=torch.float64)
        gain = env["gain_dbi"]
        low, high = gain(6, angles), gain(12, angles)
        self.assertEqual((low.argmax().item(), high.argmax().item()), (519, 245))
        delta = high - low
        self.assertAlmostEqual(delta[150].item(), 6.1, delta=0.05)
        self.assertAlmostEqual(delta[600].item(), -11.7, delta=0.05)
        env["solver"] = NEC2()
        other_low, other_high = gain(6, 15), gain(12, 15)
        self.assertAlmostEqual((other_high - other_low).item(), 6.1, delta=0.05)
        self.assertAlmostEqual((other_high - high[150]).item(), 0.8, delta=0.05)
        self.assertAlmostEqual((other_low - low[150]).item(), 0.8, delta=0.05)

    def test_mesh_check(self):
        env, _ = example(DESIGN)
        gain = env["gain_dbi"]
        original = [gain(h, [15, 60]) for h in (6, 12)]
        env["mesh"] = env["mesh"].subdivide(wire_factor=2, drive_factor=2)
        self.assertEqual(env["mesh"].segment_count, 82)
        for h, before in zip((6, 12), original, strict=True):
            torch.testing.assert_close(gain(h, [15, 60]), before, atol=0.001, rtol=0)

    def test_higher_dipole_on_both_meshes(self):
        env, _ = example(DESIGN)
        integrated = env["solver"]
        for step in (0.25, 0.05):
            env["mesh"] = env["mesh_for"](*env["dipole"](6), max_length_m=step)
            n = env["mesh"].segment_count
            readings = []
            for method in (NEC2(), integrated):
                env["solver"] = method
                readings.append(f"{env['gain_dbi'](12, 15):.1f} dBi")
            self.assertIn(f"| `{step}` | {n} | {readings[0]} | {readings[1]} |", README)

    def test_local_gradient_and_one_metre_change(self):
        env, lines = example(DESIGN + "\n" + GRADIENT)
        self.assertEqual(lines[-1], "+0.58 dB per metre")
        gain = env["gain_dbi"]
        centered = (gain(12.001, 15) - gain(11.999, 15)) / 0.002
        torch.testing.assert_close(env["slope"], centered, atol=1e-6, rtol=0)
        self.assertAlmostEqual((gain(13, 15) - gain(12, 15)).item(), 0.44, delta=0.005)

    def test_file_commands(self):
        commands = re.findall(r"^nec-neo .+$", README, re.MULTILINE)
        self.assertEqual(len(commands), 2)
        with TemporaryDirectory() as folder:
            for command in commands:
                with self.subTest(command=command):
                    _, *flags, deck, flag, name = shlex.split(command)
                    self.assertEqual(flag, "-o")
                    output = Path(folder, name)
                    self.assertEqual(main([*flags, str(ROOT / deck), flag, str(output)]), 0)
                    report = output.read_text("ascii")
                    self.assertEqual(report.count("ANTENNA INPUT PARAMETERS"), 3)
                    self.assertEqual("GALERKIN" in report.upper(), "galerkin" in flags)

    def test_illustration(self):
        path = ROOT / "docs/figures/dipole.svg"
        svg = runpy.run_path(str(path.with_name("generate_dipole.py")))["figure"]()
        self.assertIn("14.2 MHz", ET.fromstring(svg).findtext("{*}desc"))
        for value in ("0.2 dBi at 15°", "6.3 dBi at 15°", "5.7 dBi at 51.9°", "7.8 dBi at 24.5°"):
            self.assertIn(value, svg)
        self.assertEqual(svg, path.read_text(encoding="utf-8"))
