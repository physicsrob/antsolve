"""Run the standalone scripts and cross-check the answers shown to readers."""

from contextlib import redirect_stdout
from io import StringIO
from math import log10, pi
from pathlib import Path
import runpy
import unittest

import numpy as np

from necneo import Galerkin, NEC2
from necneo.design import mesh_for

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def _run(name):
    with redirect_stdout(StringIO()) as output:
        script = runpy.run_path(str(EXAMPLES / name), run_name="__main__")
    return script, output.getvalue().splitlines()


class ReleaseExamples(unittest.TestCase):
    def test_dipole_sweep(self):
        _, lines = _run("dipole_sweep.py")
        self.assertEqual(len(lines), 7)
        for solver, rows in (("nec2", lines[1:4]), ("galerkin", lines[4:])):
            for frequency, row in zip((280, 300, 320), rows, strict=True):
                name, mhz, r, x, swr, field, gain = row.split()
                self.assertEqual((name, int(mhz)), (solver, frequency))
                z = complex(float(r), float(x))
                rho = abs((z - 50) / (z + 50))
                self.assertAlmostEqual(float(swr), (1 + rho) / (1 - rho), delta=0.01)
                if frequency == 300:
                    self.assertAlmostEqual(float(field), 2.64, delta=0.02)
                    self.assertAlmostEqual(float(gain), 2.18, delta=0.01)

    def test_coil_size_and_power_balance(self):
        _, lines = _run("tune_loaded_dipole.py")
        bare, coil, loaded, change, pin, far, loss, residual = lines
        bare_z = complex(bare.split()[-2])
        loaded_z = complex(loaded.split()[-2])
        expected_nh = -bare_z.imag * 1e9 / (2 * pi * 300e6)
        self.assertAlmostEqual(float(coil.split()[-2]), expected_nh, delta=0.01)
        self.assertAlmostEqual(loaded_z.imag, 0.74, delta=0.02)
        self.assertLessEqual(float(change.split()[-1].rstrip("%")), 1)
        accepted, radiated, winding = [float(row.split()[-2]) for row in (pin, far, loss)]
        # With 1 V peak and 2 ohms in series, P_coil = (1/2) * 2 * |1/Z|².
        self.assertAlmostEqual(winding, 1000 / abs(loaded_z) ** 2, delta=0.0002)
        self.assertAlmostEqual(accepted, radiated + winding, delta=0.0002)
        self.assertLess(abs(float(residual.split()[-2])), 0.1)

    def test_routed_doublet_mesh_change(self):
        _, rows = _run("routed_doublet.py")
        for solver, start, expected in (("nec2", 1, 41.26), ("galerkin", 4, 1.18)):
            impedances = []
            for count, row in zip((49, 98), rows[start : start + 2], strict=True):
                name, n, r, x, gain = row.split()
                self.assertEqual((name, int(n)), (solver, count))
                self.assertGreater(float(gain), 5)
                impedances.append(complex(float(r), float(x)))
            shift = float(rows[start + 2].split()[-2])
            self.assertAlmostEqual(shift, abs(impedances[1] - impedances[0]), delta=0.02)
            self.assertAlmostEqual(shift, expected, delta=0.02)

    def test_yagi_gradient_against_a_small_spacing_change(self):
        script, lines = _run("yagi_spacing.py")
        yagi = script["yagi"]
        mesh = mesh_for(*yagi(0.20), counts=script["COUNTS"])

        def gain(spacing):
            s = NEC2().solve(*yagi(spacing), frequency_hz=300e6, mesh=mesh)
            return 10 * log10(s.gain(azimuth_deg=0, elevation_deg=0).item())

        _, predicted, actual, original_ratio, new_ratio = [float(row.split()[-2]) for row in lines]
        h = 0.0001
        slope = (gain(0.20 + h) - gain(0.20 - h)) / (2 * h)
        self.assertAlmostEqual(predicted, slope * 0.01, delta=0.0006)
        self.assertAlmostEqual(actual, gain(0.21) - gain(0.20), delta=0.0006)
        self.assertLess(new_ratio, original_ratio)

    def test_restarted_array_matches_a_fresh_solve(self):
        script, lines = _run("restart_array.py")
        for solver, start in ((NEC2(), 1), (Galerkin(), 3)):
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
