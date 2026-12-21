"""Check finite tube reference data with only the standard library."""

import csv
import math
from argparse import ArgumentParser
from pathlib import Path

HERE = Path(__file__).parent
REFERENCE = {"long": "quartic", "short": "fine", "wide": "fine"}
GRIDS = {
    "long": ("public", "cubic", "edge", "quartic", "outer"),
    "short": ("public", "middle", "fine"),
    "wide": ("public", "middle", "fine"),
}
CASES = ("bare", "transparent", "lossless", "lossy")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path, grids):
    groups = {grid: {} for grid in grids}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            grid, case = row.pop("grid"), row.pop("case")
            require(grid in groups and case not in groups[grid], f"Unexpected {grid}/{case}")
            data = {key: float(value) for key, value in row.items()}
            require(all(map(math.isfinite, data.values())), f"Nonfinite {grid}/{case}")
            groups[grid][case] = data
    for grid, rows in groups.items():
        require(set(rows) == set(CASES), f"Missing data in {path} on {grid}")
    return groups


def z(row):
    return complex(row["R"], row["X"])


def stationary(row):
    return complex(row["stationary_R"], row["stationary_X"])


def far(row):
    return complex(row["Fz_re"], row["Fz_im"])


def fraction(row):
    return row["heat_W"] / row["accepted_W"]


def balance(row):
    return (row["radiated_W"] + row["heat_W"]) / row["accepted_W"] - 1


def check_power(row, case, label):
    work = row["accepted_W"]
    require(work > 0 and row["radiated_W"] > 0, f"{label} expected positive power")
    require(abs(2 * work - (1 / z(row)).real) < 1e-12, f"{label} peak drive")
    require(0 <= fraction(row) < 1, f"{label} loss fraction")
    require((fraction(row) > 0) == (case == "lossy"), f"{label} loss sign")


def archive(case):
    """600-panel two-medium integral solution at x = 0.422578."""
    source = HERE.parents[1] / "lab/sheet/close.csv"
    with source.open(newline="") as stream:
        (record,) = [row for row in csv.DictReader(stream) if float(row["x"]) == 0.422578]
    require(int(record["panels"]) == 600, "Unexpected sheet resolution")
    prefix = "air_" if case == "bare" else ""
    y = complex(float(record[prefix + "G_mS"]), float(record[prefix + "B_mS"]))
    return 1000 / y


def reference(name, folder):
    groups = read(folder / f"{name}.csv", GRIDS[name])
    target = groups[REFERENCE[name]]
    base = stationary(target["bare"])
    if name == "wide":
        for state in ("bare", "lossless"):
            difference = abs(stationary(target[state]) - archive(state))
            print(f"{state} integral-equation discrepancy {difference:.7f} Ω")
            require(difference < 0.001, f"{state} archival reference")
    print(f"{name} on {REFERENCE[name]}, bare {base:.6f} Ω")
    for case in ("lossless", "lossy"):
        row = target[case]
        value = stationary(row)
        print(
            f"{case} {value:.6f} Ω, change {value - base:.6f} Ω, "
            f"heat {row['heat_W'] * 1e6:.6f} µW, {fraction(row) * 1e3:.6f} mW/W"
        )

    for grid, rows in groups.items():
        tol = 0.004 if grid == "public" else 0.001
        sizes = {(r["nr"], r["nz"]) for c, r in rows.items() if c != "bare"}
        require(len(sizes) == 1, f"{grid} changed mesh with material")
        for case, row in rows.items():
            label = f"{name}/{grid}/{case}"
            check_power(row, case, label)
            require(abs(balance(row)) < 1e-5, f"{label} power imbalance")
            require(0 <= row["residual"] < 1e-4, f"{label} equation residual")
            require(abs(stationary(row) - z(row)) < 0.005, f"{label} reaction discrepancy")
            require(abs(stationary(row) - stationary(target[case])) < tol, f"{label} impedance")
            require(abs(far(row) / far(target[case]) - 1) < 1e-4, f"{label} broadside")
            if case == "lossy":
                require(abs(row["heat_W"] / target[case]["heat_W"] - 1) < 1e-4, f"{label} heat")
            if case in ("lossless", "lossy"):
                shift = stationary(row) - stationary(rows["bare"])
                require(abs(shift - (stationary(target[case]) - base)) < tol, f"{label} shift")
        gap = abs(stationary(rows["bare"]) - stationary(rows["transparent"]))
        if gap >= 1e-4:
            # The first archived-geometry mesh misses this test. Only use
            # the finer grids after checking both against the same limit.
            require((name, grid) == ("wide", "public"), f"{name}/{grid} vacuum annulus")
            print(f"{name}/{grid} vacuum discrepancy {gap * 1e3:.4f} mΩ exceeds 0.1 mΩ")
    return target


ALTERNATE = {"long": "edge", "short": "middle", "wide": "middle"}
BANDS = ("drive", "shoulder", "arm", "last5to1", "last1")


def regional(name, folder):
    data = {grid: {} for grid in (REFERENCE[name], ALTERNATE[name])}
    with (folder / f"{name}_regions.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            require(row["name"] == name, "Wrong tube geometry")
            cells = data[row["grid"]]
            key = row["band"], row["part"]
            require(key not in cells, "Duplicate regional contribution")
            heat = float(row["heat_W"])
            shift = complex(float(row["dR"]), float(row["dX"]))
            derivative = complex(float(row["slope_re"]), float(row["slope_im"]))
            require(
                0 < heat and math.isfinite(heat + abs(shift) + abs(derivative)), "Invalid region"
            )
            cells[key] = heat, shift, derivative
    for cells in data.values():
        require(
            set(cells) == {(b, p) for b in BANDS for p in ("radial", "axial")}, "Missing region"
        )
    return data


def total(rows):
    return tuple(map(sum, zip(*rows, strict=True)))


def check_regions(name, folder):
    data = regional(name, folder)
    cases = read(folder / f"{name}.csv", GRIDS[name])
    ref = data[REFERENCE[name]]
    for grid in (REFERENCE[name], ALTERNATE[name]):
        rows = data[grid]
        heat, shift, deriv = total(rows.values())
        coat, air = cases[grid]["lossy"], cases[grid]["transparent"]
        require(abs(heat / coat["heat_W"] - 1) < 1e-9, f"{grid} regional heat")
        require(abs(shift - (stationary(coat) - stationary(air))) < 5e-5, f"{grid} reaction")
        require(abs(deriv) < 2 * abs(z(coat)) ** 2 * heat / 0.01, f"{grid} derivative bound")
        for key, (power, delta, slope) in rows.items():
            p0, d0, s0 = ref[key]
            require(abs(power - p0) < 3e-5 * heat, f"{grid} {key} power change")
            require(abs(delta - d0) < 5e-4, f"{grid} {key} shift change")
            require(abs(slope - s0) < 2e-4, f"{grid} {key} slope change")
    heat, shift, deriv = total(ref.values())
    print(f"{name} change {shift:.6f} Ω, derivative {deriv:.6f} Ω per unit relative permittivity")
    for label, values in (
        (
            "drive plus one radius on each side",
            [v for (b, _), v in ref.items() if b in ("drive", "shoulder")],
        ),
        ("last radius", [v for (b, _), v in ref.items() if b == "last1"]),
        ("axial E", [v for (_, p), v in ref.items() if p == "axial"]),
    ):
        power, delta, _ = total(values)
        print(f"  {label} {100 * power / heat:.5f}% of heat, shift {delta:.6f} Ω")
    return deriv


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    args = parser.parse_args()
    for name in REFERENCE:
        reference(name, args.folder)
        check_regions(name, args.folder)
