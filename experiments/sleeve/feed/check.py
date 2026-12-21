"""Replay the two-drive feed experiment using only the standard library."""

import csv
import math
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).parent
# Whole-tube panels, panels along the straight bridge.
GRIDS = {
    "guide": (98, 4),
    "split": (102, 8),
    "graded": (110, 16),
    "wire": (196, 8),
    "fine": (196, 8),
}
# Movement targets at fixed drive width from the site protocol.
TARGET = dict(Z0=0.001, Z1=0.001, W=0.005, C1=0.01, D0=0.001, D1=0.001, J0=0.005, J1=0.005, H=0.005)
UNITS = dict(Z0="Ω", Z1="Ω", W="Ω", C1="A", D0="A", D1="A", J0="W", J1="W", H="W")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def phasor(row, key):
    return complex(row[key + "_re"], row[key + "_im"])


def read(folder, grid):
    panels, count = GRIDS[grid]
    walls = (0, 1, 2) if grid == "fine" else (0, 1)
    rows = {}
    with (folder / f"{grid}.csv").open(newline="") as file:
        for record in csv.DictReader(file):
            require(record.pop("grid") == grid, f"Wrong grid in {grid}.csv")
            row = {key: float(value) for key, value in record.items()}
            require(all(map(math.isfinite, row.values())), f"Nonfinite value in {grid}.csv")
            width, wall = row["drive_mm"], row["wall"]
            tag = f"{grid}/{width:g}/{wall:g}"
            require(width in (40, 20) and wall in walls, f"Bad drive or wall in {tag}")
            require((width, wall) not in rows, f"Duplicate {tag}")
            require(row["panels"] == panels and row["driven"] == count * width / 40, f"Mesh {tag}")
            current = phasor(row, "I")
            work = row["feed_W"]
            require(abs(current * phasor(row, "Z") - 1) < 1e-12, f"Impedance {tag}")
            require(abs(current - phasor(row, "mean")) < 1e-14, f"Port integral {tag}")
            require(work > 0 and abs(2 * work - current.real) < 1e-14, f"Port work {tag}")
            require(0 <= row["residual"] < 1e-7, f"Residual {tag}")
            powers = [row[key] for key in ("jacket_W", "sky_W", "prop_W", "evan_W")]
            require(min(powers) > 0, f"Outgoing power or jacket heat {tag}")
            if wall != 2:
                require(row["wall_W"] > 0 if wall else row["wall_W"] == 0, f"Wall heat {tag}")
            row["imbalance"] = abs((sum(powers) + row["wall_W"]) / work - 1)
            require(row["imbalance"] < 0.001, f"Power balance {tag}")
            if not wall:
                require(abs(phasor(row, "C")) < 1e-10, f"Common current without wall {tag}")
            rows[width, wall] = row
    require(len(rows) == 2 * len(walls), f"Missing state in {grid}.csv")
    for wall in walls:
        a, b = (phasor(rows[width, wall], "cross") for width in (40, 20))
        require(abs(a - b) < 1e-11, f"Reciprocity on {grid}/{wall}")
    return rows


def observe(rows, width, placement=1):
    a, b = rows[width, 0], rows[width, placement]
    z0, z1 = phasor(a, "Z"), phasor(b, "Z")
    return dict(
        Z0=z0,
        Z1=z1,
        W=z1 - z0,
        C0=phasor(a, "C"),
        C1=phasor(b, "C"),
        D0=phasor(a, "D"),
        D1=phasor(b, "D"),
        J0=a["jacket_W"],
        J1=b["jacket_W"],
        H=b["wall_W"],
    )


def width_effect(pair, key):
    return pair[20][key] - pair[40][key]


def shunt(pair):
    """Predict W20 by adding the no-wall change of admittance in both settings."""
    full = pair[40]
    change = 1 / pair[20]["Z0"] - 1 / full["Z0"]
    predicted = full["W"] / ((1 + change * full["Z0"]) * (1 + change * full["Z1"]))
    return change, predicted - pair[20]["W"]


def spread(values):
    """Largest pairwise movement, including phase changes."""
    return max(abs(a - b) for a, b in combinations(values, 2))


def air_error(air, key):
    """How much did inserting the artificial air boundary change the width effect?"""
    if key.endswith("0"):
        return 0
    # Both wall shift and wall heat vanish in the absence of a panel.
    base = 0 if key in ("W", "H") else width_effect(air, key[0] + "0")
    return abs(width_effect(air, key) - base)


def allowance(effects, ghost):
    """Mesh span plus the paired air-wall error, relative to the smallest effect."""
    size = min(map(abs, effects))
    return (spread(effects) + ghost) / size if size else math.inf


def report(folder):
    data = {}
    for grid in GRIDS:
        rows = read(folder, grid)
        error = max(r["imbalance"] for r in rows.values())
        common = max(abs(phasor(rows[w, 0], "C")) for w in (20, 40))
        print(f"{grid:6s} max imbalance {100 * error:.3g}%, max |C0| {common:.3g} A")
        data[grid] = {w: observe(rows, w) for w in (40, 20)}
        change, miss = shunt(data[grid])
        print(f"  ΔY0 {change:.7g} S, shunt prediction error {miss:.5g} Ω")
        if grid == "fine":
            air = {w: observe(rows, w, placement=2) for w in (40, 20)}
            for w in (40, 20):
                require(abs(air[w]["W"]) < 0.01 * abs(data[grid][w]["W"]), f"Transparent wall {w}")
                print(f"  {w} mm shift {data[grid][w]['W']:.9g} Ω, with air {air[w]['W']:.7g} Ω")

    for width in (40, 20):
        for key in ("Z0", "D0", "J0"):
            reference = data["wire"][width][key]
            require(
                abs(data["fine"][width][key] / reference - 1) < 1e-8, f"Wall-free {key} {width}"
            )
        print(f"\n{width} mm, changes relative to the second mesh")
        for a, b in (("guide", "split"), ("split", "graded"), ("split", "wire"), ("wire", "fine")):
            x, y = data[a][width], data[b][width]
            changes = {
                k: abs(x[k] - y[k]) / max(abs(y[k]), 1e-7 if k == "C1" else 0) for k in TARGET
            }
            flags = [k for k in changes if changes[k] >= TARGET[k]]
            print(
                f"{a} to {b}", *(f"{k} {v * 100:.4g}%" for k, v in changes.items()), "misses", flags
            )
    print("\nPaired 20 mm minus 40 mm effects")
    for key, unit in UNITS.items():
        effects = {grid: width_effect(pair, key) for grid, pair in data.items()}
        local = spread([data[grid][40][key] for grid in ("guide", "split", "graded")])
        ghost = air_error(air, key)
        fraction = allowance(effects.values(), ghost)
        status = "resolved" if fraction < 1 / 3 else "unresolved"
        print(
            key,
            unit,
            f"fixed-40 span {local:.5g}",
            *(f"{k} {v:+.7g}" for k, v in effects.items()),
            f"span {spread(effects.values()):.4g}",
            f"air {ghost:.4g}",
            f"allowance {100 * fraction:.4g}%",
            status,
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    report(parser.parse_args().folder)
