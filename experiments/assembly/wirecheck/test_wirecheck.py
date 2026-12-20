"""Focused checks of the independent conductor predictions."""

import unittest

import numpy as np

from experiments.physics.coupled import pair
from . import cylinders as c


class Cylinders(unittest.TestCase):
    def test_modal_fields_and_spacing(self):
        from dataclasses import replace

        case = c.geometry(c.CONTROL)
        signs = (1, -1)
        solutions = [c.solve(case, s, 18, 5) for s in signs]
        equal, opposite, mixed = c.observations(solutions, mixed=True)
        for sol, row in zip(solutions, (equal, opposite), strict=True):
            power = pair.radiation(sol, order=20)
            self.assertLess(abs(row["radiated_w"] / power - 1), 1e-10)
            dx = 1e-5

            def current(step):
                obj = replace(case, spacing=case.spacing + step)
                return pair.solve(pair.moments(obj, 18, 5, sol.sign), [c.SPAN])[0].y

            slope = (current(dx) - current(-dx)) / (2 * dx)
            self.assertLess(abs(sol.derivative / slope - 1), 1e-7)
        for row in (equal, opposite, mixed):
            self.assertLess(abs(row["radiated_w"] / row["accepted_w"] - 1), 1e-9)

        # Compare the Hermitian forms for all complex drive mixtures,
        # scaling each mode by its own accepted work.
        directions, weight = c.rays(12)
        fields = np.stack([c.far(sol, directions)[1:] for sol in solutions])
        power = np.array([sol.y.real for sol in solutions])
        fields /= np.sqrt(power)[:, None, None]
        gram = np.einsum("kni,lni,n->kl", fields.conj(), fields, weight) / (2 * c.ETA)
        self.assertLess(np.linalg.norm(gram - np.eye(2), 2), 1e-9)
        # Suppress one source in the radiation integral, keeping the
        # solved currents, then add twice its power without interference.
        single = pair.radiation(replace(solutions[1], sign=0), order=20)
        self.assertGreater(2 * single, 100 * opposite["accepted_w"])

    def test_archived_control(self):
        from .tables import HERE, number, read
        from .audit import pair_report

        reference = read(HERE.parents[1] / "joint" / "wire_modes" / "circular.csv")
        data = read(HERE / "pair-control.csv")
        for row in data:
            if row["grid"] != "fine":
                continue
            expected = next(
                item
                for item in reference
                if (item["drive"], item["level"], item["order"]) == (row["drive"], "64", "14")
            )
            for key, col, scale in (("I1", "Y", 1), ("dI1", "dY", 0.002)):
                value = complex(float(expected[col + "_real"]), float(expected[col + "_imag"]))
                np.testing.assert_allclose(number(row, key) * scale, value, rtol=1e-10)
        self.assertTrue(all(r["status"] == "resolved" for r in pair_report()))
