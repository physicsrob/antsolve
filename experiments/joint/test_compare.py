"""Lock the meaning of the independent comparison before loading either result."""

from copy import deepcopy
import unittest

from .compare import EXPECTED, LIMITS, comparisons, verify_mesh


def sample():
    values = {"heat_W": 1.0}
    for prefix in ("d", "dx_", "deps_"):
        for label in ("Z", "P", "Q"):
            values[f"{prefix}{label}_re"] = 0.0
            values[f"{prefix}{label}_im"] = 0.0
    values.update(dZ_im=2.0, dP_re=3.0, dQ_im=4.0)
    return values


class Criteria(unittest.TestCase):
    def setUp(self):
        self.a = {t: {"fine": sample(), "coarse": sample()} for t in EXPECTED}
        self.b = deepcopy(self.a)

    def rows(self):
        data = list(comparisons(self.a, self.b))
        self.assertEqual(len(data), len(EXPECTED) * len(LIMITS))
        return {r["quantity"]: r for r in data if r["case"] == "reserved"}

    def test_phase_and_both_polarizations_matter(self):
        # The polarization magnitudes are identical after this phase reversal.
        for row in self.a["reserved"].values():
            row["dQ_im"] *= -1
        result = self.rows()["dF"]
        self.assertEqual(result["difference_pct"], 160.0)
        self.assertEqual(result["decision"], "disagree")

    def test_each_group_has_a_separate_refinement_budget(self):
        for team in (self.a, self.b):
            team["reserved"]["coarse"]["dZ_im"] += 0.011
            result = self.rows()["dZ"]
            self.assertEqual(result["difference_pct"], 0)
            self.assertEqual(result["decision"], "unresolved")
            team["reserved"]["coarse"]["dZ_im"] = 2

    def test_floor_for_a_vanishing_signal_is_in_physical_units(self):
        for row in self.a["reserved"].values():
            row["dx_Q_re"] = 1e-5
        result = self.rows()["dx_F"]
        self.assertAlmostEqual(result["difference_pct"], 1.0)
        self.assertEqual(result["decision"], "agree")

    def test_match_grid_and_physical_current_count(self):
        record = dict(level=2, around=12, plate=16, divisions=6, edges=3892, refinement="fine")
        verify_mesh(record, "fine")
        for altered in (dict(edges=3891), dict(plate=17), dict(refinement="metal")):
            with self.assertRaises(ValueError):
                verify_mesh(record | altered, "fine")
