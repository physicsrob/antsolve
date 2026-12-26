"""Exercise the README's 14-element Yagi with the installed public API."""

from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import re
import runpy
import shlex
from statistics import median
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.__main__ import main

ROOT = Path(__file__).resolve().parents[1]
README = (ROOT / "README.md").read_text("utf-8")
EXAMPLES = ROOT / "examples"
DEMO = runpy.run_path(str(EXAMPLES / "yagi_rejection.py"))


class RearRejection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.addClassCleanup(torch.set_num_threads, torch.get_num_threads())
        torch.set_num_threads(1)

    def test_antenna_in_readme(self):
        _, code = re.findall(r"```python\n(.*?)\n```", README, re.DOTALL)
        namespace, output = {}, StringIO()
        # The downloaded script is beside the snippet, outside the installed package.
        with patch.object(sys, "path", [str(EXAMPLES), *sys.path]), redirect_stdout(output):
            exec(compile(code, "README.md", "exec"), namespace)
        self.assertIn(f"```text\n{output.getvalue()}```", README)
        slopes = namespace["lengths"].grad
        self.assertEqual(slopes.shape, (14,))
        self.assertTrue(torch.isfinite(slopes).all())
        self.assertLess(slopes.min(), 0)
        self.assertGreater(slopes.max(), 0)
        antenna = namespace["antenna"]
        cuts = DEMO["mesh"](19)
        self.assertEqual(cuts.segment_count, 266)
        expected = DefaultSolver().solve(
            *DEMO["yagi"](DEMO["POSITION_MM"], DEMO["LENGTH_MM"]),
            mesh=cuts,
            frequency_hz=DEMO["TARGET_MHZ"] * 1e6,
        )
        torch.testing.assert_close(antenna.impedance_ohm, expected.impedance_ohm)
        angles = dict(azimuth_deg=DEMO["TARGET_DEG"], elevation_deg=0)
        torch.testing.assert_close(antenna.gain(**angles), expected.gain(**angles))

    def test_all_26_gradients(self):
        cuts = DEMO["mesh"](19)

        def loss(u):
            return DEMO["objective"](u, cuts)[0]

        u = torch.zeros(26, dtype=torch.float64, requires_grad=True)
        (gradient,) = torch.autograd.grad(loss(u), u)
        h = 1e-5
        directions = torch.eye(len(u), dtype=u.dtype)
        with torch.no_grad():
            centered = torch.stack(
                [(loss(u + h * d) - loss(u - h * d)) / (2 * h) for d in directions]
            )
        self.assertTrue((centered.abs() > 1e-3).all())
        torch.testing.assert_close(gradient, centered, rtol=1e-5, atol=1e-6)

    def test_optimizer_cut_list_and_decks(self):
        (command,) = re.findall(r"^python \S+\.py$", README, re.MULTILINE)
        self.assertEqual(shlex.split(command), ["python", "yagi_rejection.py"])
        with redirect_stdout(StringIO()) as output:
            runpy.run_path(str(EXAMPLES / shlex.split(command)[1]), run_name="__main__")
        lines = output.getvalue().splitlines()
        self.assertIn("\n".join(lines[-3:]), README)
        cut_list = np.array([[int(n) for n in row.split()[-2:]] for row in lines[2:16]])
        published = np.column_stack((DEMO["POSITION_MM"], DEMO["LENGTH_MM"]))
        np.testing.assert_array_equal(cut_list[[0, -1], 0], published[[0, -1], 0])
        self.assertTrue((np.diff(cut_list[:, 0]) > 0).all())
        self.assertEqual(DEMO["mesh"](23).segment_count, 322)
        guide = (ROOT / "docs/yagi.md").read_text("utf-8")
        rows = re.findall(r"^\| [^|]+ \| (\d+) \| (\d+) \| (\d+) \| (\d+) \|$", guide, re.M)
        np.testing.assert_array_equal(np.array(rows, dtype=int), np.c_[published, cut_list])
        for i, (name, dimensions) in enumerate((("dk7zb", published), ("default", cut_list))):
            deck = (EXAMPLES / f"yagi-{name}.nec").read_text("ascii")
            wires = [row.split() for row in deck.splitlines() if row.startswith("GW ")]
            self.assertEqual(len(wires), 16)
            self.assertIn("EX 0 3 1 0 1\n", deck)
            # The feed spans a fixed 12 mm. The arms move with the second element.
            for element, (x, length) in enumerate(dimensions):
                tip = length / 2000
                spans = [(23, -tip, tip)]
                if element == 1:
                    spans = [(11, -tip, -0.006), (1, -0.006, 0.006), (11, 0.006, tip)]
                for count, start, end in spans:
                    _, tag, *values = wires.pop(0)
                    self.assertEqual(int(tag), 16 - len(wires))
                    self.assertEqual(
                        list(map(float, values)),
                        [count, x / 1000, 0, start, x / 1000, 0, end, 0.002],
                    )
            self.assertIn(("19.73 dB", "28.96 dB")[i], lines[i - 2])
            self.assertIn(("16.11 dBi", "16.28 dBi")[i], lines[i - 2])
            self.assertIn(("1.72:1", "1.39:1")[i], lines[i - 2])

    def test_report(self):
        # The first command names the reader's own file. These two write reports.
        command, compat = re.findall(r"^antsolve .+ -o .+$", README, re.MULTILINE)
        _, deck, flag, filename = shlex.split(command)
        self.assertEqual((deck, flag, filename), ("yagi-default.nec", "-o", "yagi.out"))
        self.assertEqual(shlex.split(compat), ["antsolve", "--compat", deck, flag, "yagi-nec2.out"])
        with TemporaryDirectory() as tmp:
            output = Path(tmp, filename)
            self.assertEqual(main([str(EXAMPLES / deck), flag, str(output)]), 0)
            listing = output.read_text("ascii")
        self.assertEqual(listing.count("ANTENNA INPUT PARAMETERS"), 41)
        lines = listing.splitlines()
        # The original report included CE. Each added CM card gets its own line.
        cards = (EXAMPLES / deck).read_text("ascii").splitlines()
        credits = [card[2:] for card in cards if card.startswith("CM ")]
        self.assertEqual(lines[16 : 16 + len(credits)], [" " * 25 + s.ljust(76) for s in credits])
        self.assertEqual(len(lines), 30_945 + len(credits))
        gains = np.array(
            [
                float(row.split()[4])
                for row in lines
                if " LINEAR " in row and row.lstrip().startswith("90.00 ")
            ]
        )
        self.assertEqual(len(gains), 41 * 361)
        self.assertIn(f"{2 * len(gains):,}", README)
        gain_db = gains.reshape(41, 361)
        rejection = gain_db[:, 0] - gain_db[:, 90:271].max(axis=1)
        self.assertAlmostEqual(rejection.min(), 28.96, places=7)

    def test_figure(self):
        folder = ROOT / "docs/figures"
        figures = runpy.run_path(str(folder / "generate_rejection.py"))["figures"]()
        self.assertEqual(set(figures), {"rejection.svg", "rejection-narrow.svg"})
        for name, svg in figures.items():
            with self.subTest(name=name):
                self.assertIn("440 MHz", ET.fromstring(svg).findtext("{*}desc"))
                for value in ("19.7 dB", "29.1 dB", "+9.4 dB"):
                    self.assertIn(value, svg)
                self.assertIn(f"docs/figures/{name}", README)
                self.assertEqual(svg, (folder / name).read_text("utf-8"))

    def test_recorded_benchmark(self):
        record = json.loads((ROOT / "examples/data/yagi_default.json").read_bytes())
        self.assertEqual(record["solver"], DefaultSolver.name)
        self.assertEqual(record["target_mhz"], DEMO["TARGET_MHZ"].tolist())
        self.assertEqual(record["segments"], DEMO["mesh"](19).segment_count)
        guide = (ROOT / "docs/yagi.md").read_text("utf-8")
        self.assertIn("| L-BFGS with gradients | COBYQA without gradients |", guide)
        key = str(record["min_rejection_db"])
        row = [f"{key} dB"]
        for method in ("L-BFGS", "COBYQA"):
            hits = [r["first"][key] for r in record["runs"] if r["method"] == method]
            self.assertEqual(len(hits), 5)
            for hit in hits:
                self.assertGreaterEqual(hit["rejection_db"], record["min_rejection_db"])
                self.assertGreaterEqual(hit["realized_dbi"], record["min_realized_dbi"])
                self.assertLessEqual(hit["swr"], record["max_swr"])
            trials = median(h["trial"] for h in hits)
            seconds = median(h["seconds"] for h in hits)
            row.append(f"{trials} trials, {seconds:.1f} s")
        self.assertIn("| " + " | ".join(row) + " |", guide)


if __name__ == "__main__":
    unittest.main()
