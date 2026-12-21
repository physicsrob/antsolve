"""Check finite tube reference data with only the standard library."""

import csv
import math
from argparse import ArgumentParser
from pathlib import Path

HERE = Path(__file__).parent
REFERENCE = {"long": "quartic", "short": "fine"}
GRIDS = {
    "long": ("public", "cubic", "edge", "quartic", "outer"),
    "short": ("public", "middle", "fine"),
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


def reference(name, folder):
    groups = read(folder / f"{name}.csv", GRIDS[name])
    target = groups[REFERENCE[name]]
    base = stationary(target["bare"])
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
        require(gap < 1e-4, f"{name}/{grid} vacuum annulus")
    return target


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    args = parser.parse_args()
    for name in REFERENCE:
        reference(name, args.folder)
