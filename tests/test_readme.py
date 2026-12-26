"""Check the release version, the trimming example and the two worked examples."""

from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import re
import runpy
import shlex
from tempfile import TemporaryDirectory
from textwrap import indent
import unittest
import xml.etree.ElementTree as ET

import numpy as np
import torch

from antsolve import NEC2, DefaultSolver, __version__
from antsolve.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text("utf-8")
GUIDE = (ROOT / "docs/worked-examples.md").read_text("utf-8")
TRIM = (ROOT / "examples/README.md").read_text("utf-8").split("## Trim a 70 cm Yagi")[1]
TRIM = TRIM.split("## Dipole sweep")[0]
(OBJECTIVE,) = re.findall(r"```python\n(.*?)\n```", TRIM, re.DOTALL)
DECK, DESIGN, GRADIENT = re.findall(r"```python\n(.*?)\n```", GUIDE, re.DOTALL)
VERTICAL, IMPEDANCES = re.findall(r"```text\n(.*?)\n```", GUIDE, re.DOTALL)


def example(source):
    env = {}
    with redirect_stdout(StringIO()) as output:
        exec(compile(source, "docs/worked-examples.md", "exec"), env)
    return env, output.getvalue().splitlines()


class Readme(unittest.TestCase):
    def test_version(self):
        self.assertIn(f"**{__version__}**", README)
        self.assertIn(f"## {__version__}", (ROOT / "CHANGELOG.md").read_text("utf-8"))

    def test_first_dipole(self):
        first = re.findall(r"```python\n(.*?)\n```", README, re.DOTALL)[0]
        _, lines = example(first)
        self.assertEqual(lines, ["67.0 -34.4j ohms"])
        self.assertIn("67.0 − j34.4 Ω", README)

    def test_trim_yagi(self):
        (command,) = re.findall(r"^python examples/.+$", TRIM, re.MULTILINE)
        self.assertEqual(shlex.split(command), ["python", "examples/trim_yagi.py"])
        script = ROOT / shlex.split(command)[1]
        self.assertIn(indent(OBJECTIVE, " " * 8), script.read_text("utf-8"))
        with redirect_stdout(StringIO()) as output:
            demo = runpy.run_path(str(script), run_name="__main__")
        lines = output.getvalue().splitlines()
        self.assertEqual(demo["TARGET_MHZ"].tolist(), [420, 435, 450])
        self.assertEqual(demo["mesh"](7).segment_count, 45)
        self.assertEqual(demo["mesh"](11).segment_count, 69)
        reported = [row.split() for row in lines[1:4]]
        self.assertEqual([row[0] for row in reported], ["Reflector", "Driven", "Director"])
        self.assertEqual([int(row[2]) for row in reported], [345, 320, 282])
        for i, name in enumerate(("original", "trimmed"), start=1):
            with self.subTest(name=name):
                lengths = torch.tensor([float(row[i]) for row in reported], dtype=torch.float64)
                gain, swr = demo["response"](NEC2(), lengths, demo["mesh"](11), demo["SWEEP_MHZ"])
                self.assertIn(f"Worst SWR {swr.max():.2f}:1", lines[-3 + i])
                self.assertIn(f"Minimum realized gain {gain.min():.2f} dBi", lines[-3 + i])
                # The decks and the Python antenna must represent the same cut list.
                deck = (ROOT / f"examples/yagi-{name}.nec").read_bytes()
                results = NEC2().simulate(deck).results
                self.assertEqual([r.frequency_mhz for r in results], list(range(420, 451)))
                z = np.array([r.impedances[0] for r in results])
                accepted = 4 * 50 * z.real / np.abs(z + 50) ** 2
                forward = np.array([r.observations[0].pattern.total_db[0] for r in results])
                np.testing.assert_allclose(
                    gain, forward + 10 * np.log10(accepted), rtol=0, atol=1e-9
                )
                rho = np.sqrt(1 - accepted)
                np.testing.assert_allclose(swr, (1 + rho) / (1 - rho), rtol=0, atol=1e-9)
                if name == "trimmed":
                    self.assertLess(swr.max().item(), 2)
                    self.assertGreater(gain.min().item(), 7)

    def test_trim_gradient(self):
        # Check the printed objective against separate solves along each length.
        demo = runpy.run_path(str(ROOT / "examples/trim_yagi.py"))
        solver, cuts = DefaultSolver(), demo["mesh"](7)
        start = demo["ORIGINAL_MM"]

        def readings(lengths):
            return demo["response"](solver, lengths, cuts, demo["TARGET_MHZ"])

        def evaluate(lengths):
            gain, swr = readings(lengths)
            return -gain.mean() + 10 * sum(max(v.item() - 1.8, 0) ** 2 for v in swr)

        lengths = start.clone().requires_grad_()
        gain, swr = readings(lengths)
        exec(OBJECTIVE, {"gain_dbi": gain, "swr": swr})
        step_mm = 0.001
        directions = torch.eye(len(start), dtype=start.dtype)
        centered = torch.stack(
            [
                (evaluate(start + step_mm * d) - evaluate(start - step_mm * d)) / (2 * step_mm)
                for d in directions
            ]
        )
        self.assertTrue((centered.abs() > 1e-3).all())
        torch.testing.assert_close(lengths.grad, centered, rtol=1e-5, atol=1e-6)

    def test_yagi_listing(self):
        (command,) = re.findall(r"^antsolve .+$", TRIM, re.MULTILINE)
        _, mode, deck, flag, filename = shlex.split(command)
        self.assertEqual(mode, "--compat")
        self.assertIn(f"cd examples\n{command}", TRIM)
        self.assertEqual((deck, flag), ("yagi-trimmed.nec", "-o"))
        with TemporaryDirectory() as folder:
            output = Path(folder, filename)
            self.assertEqual(main([mode, str(ROOT / "examples" / deck), flag, str(output)]), 0)
            listing = output.read_text("ascii")
        self.assertEqual(listing.count("ANTENNA INPUT PARAMETERS"), 31)
        self.assertEqual(len(listing.splitlines()), 6615)
        variable = ("NUMERICAL ELECTROMAGNETICS CODE", "FILL=", "RUN TIME =")
        fixed = [row for row in listing.splitlines() if not row.lstrip().startswith(variable)]
        self.assertEqual(len(fixed), 6582)
        self.assertIn(f"{len(fixed):,}", TRIM)

    def test_yagi_figure(self):
        folder = ROOT / "docs/figures"
        figures = runpy.run_path(str(folder / "generate_yagi.py"))["figures"]()
        self.assertEqual(set(figures), {"yagi.svg", "yagi-narrow.svg"})
        for name, svg in figures.items():
            with self.subTest(name=name):
                self.assertIn("450 MHz", ET.fromstring(svg).findtext("{*}desc"))
                for value in ("1.93 dBi", "7.31 dBi", "+5.4 dB", "11.44:1", "1.85:1"):
                    self.assertIn(value, svg)
                self.assertIn(f"../docs/figures/{name}", TRIM)
                self.assertEqual(svg, (folder / name).read_text("utf-8"))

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
        self.assertEqual(run.solver, "default")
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
            self.assertIn(f"| `{step}` | {n} | {readings[0]} | {readings[1]} |", GUIDE)

    def test_local_gradient_and_one_metre_change(self):
        env, lines = example(DESIGN + "\n" + GRADIENT)
        self.assertEqual(lines[-1], "+0.58 dB per metre")
        gain = env["gain_dbi"]
        centered = (gain(12.001, 15) - gain(11.999, 15)) / 0.002
        torch.testing.assert_close(env["slope"], centered, atol=1e-6, rtol=0)
        self.assertAlmostEqual((gain(13, 15) - gain(12, 15)).item(), 0.44, delta=0.005)

    def test_file_commands(self):
        commands = re.findall(r"^antsolve .+$", GUIDE, re.MULTILINE)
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
                    self.assertEqual("Antsolve, default solver" in report, "--compat" not in flags)

    def test_dipole_figure(self):
        path = ROOT / "docs/figures/dipole.svg"
        svg = runpy.run_path(str(path.with_name("generate_dipole.py")))["figure"]()
        self.assertIn("14.2 MHz", ET.fromstring(svg).findtext("{*}desc"))
        for value in ("0.2 dBi at 15°", "6.3 dBi at 15°", "5.7 dBi at 51.9°", "7.8 dBi at 24.5°"):
            self.assertIn(value, svg)
        self.assertEqual(svg, path.read_text(encoding="utf-8"))
