"""Check the cut locations and small complex changes independently of total power."""

import csv
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from . import check


def read(name):
    with (check.HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


class CoverageReplay(TestCase):
    def test_missing_or_misplaced_cut(self):
        rows = read("axial.csv")
        i = next(i for i, row in enumerate(rows) if row["case"] == "combined")
        with TemporaryDirectory() as folder:
            path = Path(folder) / "axial.csv"
            for key in ("inner_m", "start_m", "end_m"):
                with self.subTest(key=key):
                    wrong = rows[i] | {key: float(rows[i][key]) + 1e-6}
                    write(path, [*rows[:i], wrong, *rows[i + 1 :]])
                    with self.assertRaisesRegex(ValueError, "combined cut"):
                        check.straight(Path(folder), "axial", (2, 3))
            write(path, rows[:-1])
            with self.assertRaisesRegex(ValueError, "missing shapes"):
                check.straight(Path(folder), "axial", (2, 3))

    def test_small_change_with_unchanged_work_balance(self):
        # Make a synthetic routed control exactly match the axial solution.
        # An 8 mΩ change passes the absolute tolerance, but spoils the 0.49 Ω
        # response at the centre. Keep the drive and power balance consistent.
        rows = read("axial.csv")
        with TemporaryDirectory() as folder, redirect_stdout(StringIO()):
            path = Path(folder)
            write(path / "axial.csv", rows)
            for row in rows:
                row["grid"] = {"2": "12", "3": "24"}[row["grid"]]
            write(path / "routed.csv", rows)
            check.compare(path)
            for row in rows:
                if row["case"] == "centre":
                    row["Z_im"] = float(row["Z_im"]) + 0.008
                    z = complex(float(row["Z_re"]), row["Z_im"])
                    row["accepted_W"] = 0.5 * (1 / z).real
                    row["radiated_W"] = row["accepted_W"] - float(row["heat_W"])
            write(path / "routed.csv", rows)
            with self.assertRaisesRegex(ValueError, "centre paired change"):
                check.compare(path)

    def test_bend_impedance_slope_sign(self):
        # Synthetic control with matching total power and field integrals.
        # Reversing a complex slope preserves its modulus.
        sample = dict(
            bare_re=50,
            bare_im=-2,
            coated_re=50,
            coated_im=0,
            heat_W=0.001,
            accepted_W=0.01,
            radiated_W=0.009,
            direct_re=1,
            direct_im=-0.5,
            direct_W=0.001,
            quadrature_re=1,
            quadrature_im=-0.5,
            quadrature_W=0.001,
            slope_re=1,
            slope_im=-0.5,
            slope_W=0.001,
        )
        rows = [dict(panels=n, m=m, **sample) for n, m in ((2, 1), (4, 1), (4, 2))]
        with TemporaryDirectory() as folder, redirect_stdout(StringIO()):
            output = Path(folder) / "bends.csv"
            write(output, rows)
            check.curved(Path(folder))
            rows[0].update(slope_re=-1, slope_im=0.5)
            write(output, rows)
            with self.assertRaisesRegex(ValueError, "first variation"):
                check.curved(Path(folder))
            rows[0].update(slope_re=1, slope_im=-0.5)
            rows[-1].update(bare_im=2)
            write(output, rows)
            with self.assertRaisesRegex(ValueError, "coating shift"):
                check.curved(Path(folder))
