"""The public replay may observe a pattern without modifying the requested actions."""

from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from experiments.solvers.modern import programs
from necneo.solvers import deck

WIRE = """CE
GW 1 11 -.24 0 .3 .24 0 .3 .001
GE
{ground}FR 0 2 0 0 285 5
EX 0 1 6 0 1
RP 0 5 4 1000 0 0 45 90
EN
"""


class PowerReadout(unittest.TestCase):
    def test_first_drive_and_requested_points(self):
        original = deck._solution
        for ground, points in (("", 40), ("GN 1\n", 24), ("GN 0 0 0 0 13 .005\n", 24)):
            with self.subTest(ground=ground), TemporaryDirectory() as folder:
                data = WIRE.format(ground=ground).encode("ascii")
                path = Path(folder) / "input.nec"
                path.write_bytes(data)
                case = "sample", "dipole", path, sha256(data).hexdigest()
                ordinary = programs.evaluate(*case)
                observed = programs.evaluate(*case, power=True)
                self.assertIs(deck._solution, original)
                self.assertEqual(ordinary[:8], observed[:8])
                self.assertEqual(observed[2:8], (2, 2, points, 0, "", "ok"))
                if ground.startswith("GN 0"):
                    self.assertEqual(observed[8:], ("", "", ""))
                else:
                    n, first, refined = observed[8:]
                    self.assertGreaterEqual(n, 16)
                    self.assertLess(abs(float(first) - float(refined)), 1e-8)
                    self.assertLess(abs(float(refined)), 1e-3)
                with self.assertRaisesRegex(ValueError, "archive content changed"):
                    programs.evaluate(*case[:3], "different")
