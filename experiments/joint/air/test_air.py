"""Small live cross-check and an audit of the retained air evidence."""

import math
import unittest

from experiments.physics.joint.evidence import read

from .study import HERE, assess, recorded


class AirTest(unittest.TestCase):
    def test_direct_solve(self):
        """Check block elimination, reciprocity signs and the mixed slope."""
        import numpy as np
        import torch

        from antsolve import DefaultSolver

        from .model import HZ, Mesh, System

        # Exercise the same block reuse as the cube refinement. The direct
        # check below has no cached interactions and starts from the new mesh.
        coarse = System(Mesh(5, 1, 5, 1, 8, 6)).assemble()
        s = System(Mesh(5, 1, 5, 2, 8, 6), coarse, loop_correction=True).assemble()
        h = 0.00025
        shifted = {(mode, move): row["S"] for mode, move, row in s.displacements([h])}
        for plate, mode in ((False, "bare"), (True, "plate")):
            with self.subTest(mode=mode):
                result = s.evaluate(plate)
                eps = torch.tensor(1.0, dtype=torch.float64, requires_grad=True)
                shifts = torch.zeros((2 + int(plate), 3), dtype=torch.float64, requires_grad=True)
                direct = DefaultSolver().solve_surfaces(
                    s.port,
                    sheets=(s.sheet,) if plate else (),
                    solid=s.block,
                    frequency_hz=HZ,
                    shifts=shifts,
                    epsilon_r=eps,
                    order=s.grid.order,
                    mutual_order=s.grid.mutual,
                )
                z = direct.impedance
                re = torch.autograd.grad(z.real, (eps, shifts), retain_graph=True)
                im = torch.autograd.grad(z.imag, (eps, shifts))
                expected = [
                    z.item(),
                    complex(re[0].item(), im[0].item()),
                    complex(re[1][-1, 0].item(), im[1][-1, 0].item()),
                ]
                np.testing.assert_allclose(
                    [result["Z"], result["S"], result["Zx"]], expected, rtol=1e-8, atol=2e-7
                )
                fd = (shifted[mode, h] - shifted[mode, -h]) / (2 * h)
                np.testing.assert_allclose(result["Tx"], fd, rtol=5e-5)

    def test_stored(self):
        rows = recorded()
        self.assertEqual([r["quantity"] for r in rows], ["S", "Tx"])
        self.assertEqual([r["status"] for r in rows], ["pass", "pass"])
        for row, saved in zip(rows, read(HERE / "comparison.csv"), strict=True):
            self.assertEqual(row.keys(), saved.keys())
            for name, value in row.items():
                if isinstance(value, str):
                    self.assertEqual(value, saved[name])
                else:
                    self.assertTrue(math.isclose(value, float(saved[name]), rel_tol=1e-12), name)

    def test_decision(self):
        """A missing interaction or too much refinement drift must block a pass."""
        rows, moves = read(HERE / "measure.csv"), read(HERE / "moves.csv")
        with self.assertRaisesRegex(ValueError, "displacement"):
            assess(rows, moves[:-1])
        omission = next(row for row in rows if row["mode"] == "omit")
        plate = next(row for row in rows if row["case"] == "anchor" and row["mode"] == "plate")
        omission.update(plate, mode="omit")
        self.assertEqual([r["status"] for r in assess(rows, moves)], ["fail", "fail"])
        trial = next(row for row in rows if row["case"] == "cube" and row["mode"] == "plate")
        trial.update(S_re=2, Tx_re=20)
        self.assertEqual([r["status"] for r in assess(rows, moves)], ["unresolved", "unresolved"])


if __name__ == "__main__":
    unittest.main()
