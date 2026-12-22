"""Run the standalone scripts and cross-check the answers shown to readers."""

from contextlib import redirect_stdout
from io import StringIO
from math import log10, pi
from pathlib import Path
import re
import runpy
import unittest

import numpy as np
import torch

from antsolve import DefaultSolver, NEC2
from antsolve.design import mesh_for, solve
from antsolve.design.diagnostics import power_balance

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _run(name):
    with redirect_stdout(StringIO()) as output:
        script = runpy.run_path(str(EXAMPLES / name), run_name="__main__")
    return script, output.getvalue().splitlines()


class ReleaseExamples(unittest.TestCase):
    def test_dipole_sweep(self):
        _, lines = _run("dipole_sweep.py")
        self.assertEqual(len(lines), 7)
        for solver, rows in (("nec2", lines[1:4]), ("default", lines[4:])):
            for frequency, row in zip((280, 300, 320), rows, strict=True):
                name, mhz, r, x, swr, field, gain = row.split()
                self.assertEqual((name, int(mhz)), (solver, frequency))
                z = complex(float(r), float(x))
                rho = abs((z - 50) / (z + 50))
                self.assertAlmostEqual(float(swr), (1 + rho) / (1 - rho), delta=0.01)
                if frequency == 300:
                    self.assertAlmostEqual(float(field), 2.64, delta=0.02)
                    self.assertAlmostEqual(float(gain), 2.18, delta=0.01)

    def test_line_parameters_guide(self):
        guide = EXAMPLES.parent / "docs/line-parameters.md"
        (snippet,) = re.findall(r"```python\n(.*?)\n```", guide.read_text("utf-8"), re.S)
        env = {}
        with redirect_stdout(StringIO()):
            exec(compile(snippet, str(guide), "exec"), env)
        z = env["z"].item()
        self.assertAlmostEqual(z.real, 220.399, places=3)
        self.assertAlmostEqual(z.imag, 0.364, places=3)
        self.assertAlmostEqual(env["slope"].item(), 25.70, places=2)
        left, right = env["line"].jacket_heat(2.0).tolist()
        self.assertAlmostEqual(1e6 * left, 3.54, places=2)
        self.assertAlmostEqual(1e6 * right, 3.47, places=2)

    def test_insulated_pair_gradient_and_heat(self):
        script, lines = _run("insulated_pair.py")
        self.assertEqual(len(lines), 3)
        for row, expected in zip(lines[1:], (112.949 + 0.670j, 220.399 + 0.364j), strict=True):
            spacing, real, imag, slope, heat1, heat2 = row.split()
            self.assertAlmostEqual(abs(complex(real + imag) - expected), 0, delta=0.001)
            section, d, step = script["section"], float(spacing), 0.0001
            z1 = section(d + step).characteristic_impedance
            z0 = section(d - step).characteristic_impedance
            self.assertAlmostEqual(float(slope), ((z1 - z0).real / (2 * step)).item(), delta=0.001)
            # With 2 V peak, dielectric heat per metre equals -2 omega Im(C).
            heat = -4 * pi * 10e6 * section(d).capacitance.imag.item()
            self.assertAlmostEqual(float(heat1) + float(heat2), 1e6 * heat, delta=0.011)

    def test_coil_size_and_power_balance(self):
        _, lines = _run("tune_loaded_dipole.py")
        bare, coil, loaded, change, pin, far, loss, residual = lines
        bare_z = complex(bare.split()[-2])
        loaded_z = complex(loaded.split()[-2])
        expected_nh = -bare_z.imag * 1e9 / (2 * pi * 300e6)
        self.assertAlmostEqual(float(coil.split()[-2]), expected_nh, delta=0.01)
        self.assertAlmostEqual(loaded_z.imag, 0.0, delta=0.02)
        self.assertLessEqual(float(change.split()[-1].rstrip("%")), 1)
        accepted, radiated, winding = [float(row.split()[-2]) for row in (pin, far, loss)]
        # With 1 V peak and 2 ohms in series, P_coil = (1/2) * 2 * |1/Z|².
        self.assertAlmostEqual(winding, 1000 / abs(loaded_z) ** 2, delta=0.0002)
        self.assertAlmostEqual(accepted, radiated + winding, delta=0.0002)
        self.assertLess(abs(float(residual.split()[-2])), 0.1)

    def test_routed_doublet_mesh_change(self):
        _, rows = _run("routed_doublet.py")
        for solver, start, expected in (("nec2", 1, 41.26), ("default", 4, 0.09)):
            impedances = []
            for count, row in zip((49, 98), rows[start : start + 2], strict=True):
                name, n, r, x, gain = row.split()
                self.assertEqual((name, int(n)), (solver, count))
                self.assertGreater(float(gain), 5)
                impedances.append(complex(float(r), float(x)))
            shift = float(rows[start + 2].split()[-2])
            self.assertAlmostEqual(shift, abs(impedances[1] - impedances[0]), delta=0.02)
            self.assertAlmostEqual(shift, expected, delta=0.02)

    def test_line_spacing_gradient_agrees_with_integrated_radiation(self):
        # Remove the soil. In free space this lossless antenna must have
        # resistance 2 P_rad / |I_feed|² at every spacing.
        layout = runpy.run_path(str(EXAMPLES / "routed_doublet.py"))["layout"]
        mesh = mesh_for(*layout()[:2], max_length_m=1.0)

        def station(mm):
            wires, feed, _ = layout(spacing_m=mm / 1000)
            return solve(wires, feed, mesh=mesh, frequency_hz=7.1e6)

        def from_pattern(mm):
            s = station(mm)
            p = power_balance(s, orders=(16, 32))
            r = 2 * p.far_w / s.feed_current_a.abs().square()
            self.assertAlmostEqual(r.item(), s.impedance_ohm.real.item(), delta=2e-5)
            return r.item()

        spacing = torch.tensor(100.0, requires_grad=True, dtype=torch.float64)
        (slope,) = torch.autograd.grad(station(spacing).impedance_ohm.real, spacing)
        h = 0.1
        change = (from_pattern(100 + h) - from_pattern(100 - h)) / (2 * h)
        self.assertLess(change, -0.17)
        self.assertAlmostEqual(slope.item(), change, delta=1e-6)

    def test_yagi_gradient_against_a_small_spacing_change(self):
        script, lines = _run("yagi_spacing.py")
        yagi = script["yagi"]
        mesh = mesh_for(*yagi(0.20), counts=script["COUNTS"])

        def gain(spacing):
            s = DefaultSolver().solve(*yagi(spacing), frequency_hz=300e6, mesh=mesh)
            return 10 * log10(s.gain(azimuth_deg=0, elevation_deg=0).item())

        _, predicted, actual, original_ratio, new_ratio = [float(row.split()[-2]) for row in lines]
        h = 0.0001
        slope = (gain(0.20 + h) - gain(0.20 - h)) / (2 * h)
        self.assertAlmostEqual(predicted, slope * 0.01, delta=0.0006)
        self.assertAlmostEqual(actual, gain(0.21) - gain(0.20), delta=0.0006)
        self.assertLess(new_ratio, original_ratio)

    def test_restarted_array_matches_a_fresh_solve(self):
        script, lines = _run("restart_array.py")
        for solver, start in ((NEC2(), 1), (DefaultSolver(), 3)):
            drive = "EX 0 1 8 0 1\nEX 0 2 8 0 0 1\nRP 0 1 2 1000 90 0 0 180\nEN\n"
            (fresh,) = solver.simulate(script["ARRAY"] + drive).results
            expected = fresh.observations[0].pattern.total_db
            self.assertGreater(expected[1] - expected[0], 3)
            for row, phase in zip(lines[start : start + 2], (90, -90), strict=True):
                name, angle, px, mx = row.split()
                self.assertEqual((name, int(angle)), (solver.name, phase))
                gains = [float(px), float(mx)]
                np.testing.assert_allclose(
                    gains if phase == 90 else gains[::-1], expected, rtol=0, atol=0.0051
                )


if __name__ == "__main__":
    unittest.main()
