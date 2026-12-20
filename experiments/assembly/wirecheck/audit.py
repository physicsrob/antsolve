"""Recompute reference spreads from the saved observations, standard library only."""

import argparse
from math import hypot, isfinite
from pathlib import Path

from .tables import HERE, number, read


def gap(result, reference, floor):
    """Magnitude of a complex error, or vector norm across polarizations, in percent."""
    if not isinstance(reference, tuple):
        return 100 * abs(result - reference) / max(abs(reference), floor)
    delta = hypot(*(abs(a - b) for a, b in zip(result, reference, strict=True)))
    return 100 * delta / max(hypot(*map(abs, reference)), floor)


def unique(rows, keys, labels):
    records = {tuple(r[key] for key in keys): r for r in rows}
    if len(rows) != len(records) or set(records) != set(labels):
        raise ValueError("duplicate, missing or unexpected measurements")
    for row in rows:
        for key, value in row.items():
            if key not in keys and not isfinite(float(value)):
                raise ValueError(f"nonfinite {key}")
    return records


def check_modes(data, grid, reserved):
    a, b = data["equal", grid], data["opposite", grid]
    for key in ("I", "dI"):
        for row, sign in ((a, 1), (b, -1)):
            if abs(number(row, key + "1") - sign * number(row, key + "2")) > 1e-12:
                raise ValueError("inconsistent drive symmetry")
    if reserved:
        v = -0.4 + 0.7j
        for key in ("I1", "I2", "dI1", "dI2", "Fp", "Fq"):
            expected = ((1 + v) * number(a, key) + (1 - v) * number(b, key)) / 2
            if abs(number(data["mixed", grid], key) - expected) > 1e-12:
                raise ValueError("inconsistent mixed response")


def pair_report(directory=HERE, *, reserved=False):
    name = "pair-reserved.csv" if reserved else "pair-control.csv"
    drives = ("equal", "opposite", "mixed") if reserved else ("equal", "opposite")
    grids = {"fine": (64, 14), "axial": (40, 14), "angular": (64, 10), "quadrature": (64, 14)}
    data = unique(
        read(Path(directory) / name),
        ("drive", "grid"),
        {(mode, grid) for mode in drives for grid in grids},
    )
    for grid in grids:
        check_modes(data, grid, reserved)
    results = []
    for mode in drives:
        values = {}
        power_error = 0
        for grid, (n, m) in grids.items():
            row = data[mode, grid]
            if float(row["spacing_m"]) != (0.00234 if reserved else 0.0022) or (
                int(row["axial"]),
                int(row["angular"]),
            ) != (n, m):
                raise ValueError(f"incorrect fixture in {name}")
            vals = {key: number(row, key) for key in ("I1", "I2", "dI1", "dI2")}
            vals["F"] = number(row, "Fp"), number(row, "Fq")
            vals["work"], vals["radiation"] = float(row["accepted_w"]), float(row["radiated_w"])
            voltage = {"equal": 1, "opposite": -1, "mixed": -0.4 + 0.7j}[mode]
            work = 0.5 * (vals["I1"] + voltage.conjugate() * vals["I2"]).real
            if work <= 0 or abs(vals["work"] / work - 1) > 1e-10:
                raise ValueError("inconsistent port work")
            power_error = max(power_error, 100 * abs(vals["radiation"] / work - 1))
            values[grid] = vals
        for key, floor, limit in (
            ("I1", 1e-6, 1),
            ("I2", 1e-6, 1),
            ("dI1", 1e-3, 3),
            ("dI2", 1e-3, 3),
            ("F", 1e-5, 2),
            ("work", 1e-9, 1),
            ("radiation", 1e-9, 1),
        ):
            changes = {
                grid: gap(vals[key], values["fine"][key], floor)
                for grid, vals in values.items()
                if grid != "fine"
            }
            status = (
                "resolved"
                if max(changes.values()) < limit / 2 and power_error < 0.1
                else "unresolved"
            )
            results.append(
                dict(
                    drive=mode,
                    quantity=key,
                    status=status,
                    balance_pct=power_error,
                    **{grid + "_pct": value for grid, value in changes.items()},
                )
            )
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=HERE)
    parser.add_argument("--reserved", action="store_true")
    flags = parser.parse_args()
    for row in pair_report(flags.directory, reserved=flags.reserved):
        print(
            row["drive"],
            row["quantity"],
            row["status"],
            *(f"{k}={v:.6g}%" for k, v in row.items() if k.endswith("_pct")),
        )


if __name__ == "__main__":
    main()
