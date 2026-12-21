"""Check that passing total power cannot hide errors in the small observables."""

from unittest import TestCase

from ..assembly.wirecheck.tables import read
from . import check_earth as earth
from . import check_insulation as jacket
from . import check_panel as wall


class Feed(TestCase):
    def setUp(self):
        self.rows = read(jacket.HERE / "level3.csv")

    def test_transparent_shift_despite_balance(self):
        row = next(r for r in self.rows if r["label"] == "transparent")
        # Keep the same real admittance, hence the same accepted power.
        y = 1 / jacket.number(row, "Z")
        bad = 1 / (y + 0.001j)
        row.update(Z_re=bad.real, Z_im=bad.imag)
        with self.assertRaisesRegex(ValueError, "transparent"):
            jacket.observations(self.rows)

    def test_material_derivative_cannot_exceed_loss_bound(self):
        row = next(r for r in self.rows if r["label"] == "coated")
        row["slope_im"] = 1e3
        with self.assertRaisesRegex(ValueError, "loss bound"):
            jacket.observations(self.rows)


class Ground(TestCase):
    def setUp(self):
        self.rows = read(earth.HERE / "soil/nominal_fine.csv")

    def test_near_field_transmission_matters(self):
        self.rows[1]["evan_w"] = 0
        with self.assertRaisesRegex(ValueError, "work"):
            earth.pair(self.rows, "nominal", "fine")

    def test_placement_and_phase_are_fixed(self):
        with self.assertRaisesRegex(ValueError, "height"):
            earth.pair(self.rows, "lifted", "fine")
        self.rows[1]["Fq1_im"] = -float(self.rows[1]["Fq1_im"])
        with self.assertRaisesRegex(ValueError, "normalization"):
            earth.pair(self.rows, "nominal", "fine")

    def test_mast_present_exactly_once(self):
        with self.assertRaisesRegex(ValueError, "duplicate"):
            earth.pair([self.rows[0], self.rows[0]], "nominal", "fine")

    def test_scale_small_changes_independently(self):
        a, b = earth.pair(self.rows, "nominal", "fine")
        shifted = b | {"Z": b["Z"] + 0.1j}
        changes = earth.ref.differences(shifted, a)
        self.assertLess(earth.gap(shifted["Z"], b["Z"], 0.01), 1)
        self.assertGreater(earth.gap(changes["delta"], b["delta"], 0.01), 1)


class Wall(TestCase):
    def test_wall_and_soil_controls(self):
        row = wall.load(wall.FINAL, ground=True)
        for bad, message in (
            ({"evan_W": 0}, "nonpositive"),
            ({"bare_prop_W": row["prop_W"]}, "wrong split"),
            ({"power_order": 14}, "independent"),
            ({"common_A_re": float("nan")}, "nonfinite"),
            ({"bare_common_A_im": 1e-6}, "exchange symmetry"),
        ):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, message):
                wall.validate(row | bad, ground=True)

    def test_balanced_coarse_mesh_fails_air_control(self):
        coarse = wall.load("first", ground=False)
        self.assertLess(abs(float(coarse["imbalance"])), 1e-9)
        self.assertGreater(wall.air_error(coarse)[0], 10)
        self.assertLess(wall.air_error(wall.load(wall.FINAL, ground=False))[0], 1)

    def test_small_change_and_independent_refinement(self):
        row = wall.load(wall.FINAL, ground=False)
        # One small derivative step should be measured against its own
        # scale, and the refinement budget is half the comparison budget.
        bigger = row | {"dZ_re": float(row["dZ_re"]) + 0.004}

        def resolved(value, comparison):
            tests = wall.report(row, {"one": value}, comparison)
            return {r["quantity"]: r["resolved"] for r in tests}

        self.assertTrue(all(resolved(row, bigger).values()))
        self.assertFalse(resolved(bigger, row)["dZ"])

    def test_material_heat_and_residual(self):
        row = wall.load(wall.FINAL, ground=False)
        for bad in ({"heat_W": -1e-12}, {"vacuum_heat_W": 1e-9}, {"residual": 1e-3}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                wall.validate(row | bad, ground=False)
