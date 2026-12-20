"""Replay the published-curve comparisons with just the standard library."""

from argparse import ArgumentParser
import csv
from itertools import combinations
from math import isfinite
from pathlib import Path
from statistics import median

from ...physics.figure6.compare import admittance_bounds

HERE = Path(__file__).resolve().parent
PHYSICS = HERE.parent.parent / "physics"
PEAK = (25, 26, 27)
STEP = 590 / 60
GRAPH_MHZ = 0.6
GRAPH_OHM = 9
GROUPS = {"sweep": 154, "controls": 12, "refine": 36, "separate": 14, "depth": 10}


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def z(row):
    return complex(float(row["r"]), float(row["x"]))


def change(row):
    return complex(float(row["dg_us"]), float(row["db_us"]))


def records(directory):
    table = {}
    for name, count in GROUPS.items():
        rows = read(directory / (name + ".csv"))
        if len(rows) != count:
            raise ValueError(f"incomplete study {name}")
        for row in rows:
            n = int(row["n"])
            key = n, row["case"], row["method"], row["wire"], int(row["eps"])
            if key in table:
                raise ValueError(f"duplicate state {key}")
            for k, v in row.items():
                if k not in ("case", "method", "wire") and v and not isfinite(float(v)):
                    raise ValueError(f"nonfinite {k} in {key}")
            if abs(float(row["mhz"]) - (10 + n * STEP)) > 1e-6:
                raise ValueError("frequency grid changed")
            bare = complex(float(row["bare_r"]), float(row["bare_x"]))
            if abs(1e6 * (1 / z(row) - 1 / bare) - change(row)) > 1e-5:
                raise ValueError(f"admittance change differs from impedances for {key}")
            if row["method"] == "hybrid" and row["wire"] == "ring":
                if abs(float(row["imbalance"])) > 1e-7:
                    raise ValueError(f"check power for {key}")
            table[key] = row
    return table


def shared_offset(n, solved, dots):
    """Look for one frequency shift that could explain both plotted components.

    On each side, interpolate the two neighbouring marker ordinates linearly.
    Intersect the intervals satisfying both vertical reading allowances.
    """
    ranges = []
    for side in (-1, 1):
        low, high = 0, GRAPH_MHZ
        for part in ("R", "X"):
            center = dots[n, part]
            next_value = dots.get((n + side, part))
            error = float(solved[part.lower()]) - center
            if next_value is None:
                high = 0
            if next_value is None or next_value == center:
                if abs(error) > GRAPH_OHM:
                    high = -1
                continue
            slope = (next_value - center) / STEP
            a, b = sorted(((error - GRAPH_OHM) / slope, (error + GRAPH_OHM) / slope))
            low, high = max(low, a), min(high, b)
        if low <= high:
            ranges.append(sorted((side * low, side * high)))
    return ranges


def reading_width(n, part, dots):
    if all((n + d, part) in dots for d in (-1, 1)):
        slope = max(abs(dots[n + d, part] - dots[n, part]) for d in (-1, 1)) / STEP
        return GRAPH_OHM + GRAPH_MHZ * slope
    return GRAPH_OHM


def figures(table, data):
    dots = {(int(r["n"]), r["part"]): float(r["loaded_ohm"]) for r in data}
    if len(data) != 99 or set(dots) != {(n, p) for p in "RX" for n in range(10, 60)} - {(36, "X")}:
        raise ValueError("missing or duplicate hybrid symbol")
    curve = {n: table[n, "uniform", "hybrid", "ring", 2] for n in range(10, 60)}
    for part in ("R", "X"):
        difference = {
            n: float(curve[n][part.lower()]) - v for (n, p), v in dots.items() if p == part
        }
        misses = {n: round(e, 2) for n, e in difference.items() if abs(e) > GRAPH_OHM}
        wider = sum(abs(e) <= reading_width(n, part, dots) for n, e in difference.items())
        errors = list(map(abs, difference.values()))
        print(
            f"{part} median {median(errors):.3f} Ω, max {max(errors):.3f} Ω, "
            f"tight {len(errors) - len(misses)}/{len(errors)}, wider {wider}/{len(errors)}"
        )
        print("Fixed-grid misses in ohms", misses)
    offsets = {n: shared_offset(n, c, dots) for n, c in curve.items() if (n, "X") in dots}
    print("Joint horizontal allowances", sum(map(bool, offsets.values())), "of", len(offsets))
    for n in (25, 28):
        print(f"n={n}, compatible shifts (MHz)", offsets[n])
    trace = read(PHYSICS / "figure6" / "plot.csv")
    for wire in ("ring", "reduced", "span"):
        count = 0
        for r in trace:
            if not r["bare_min_ohm"]:
                continue
            row = table[int(r["n"]), "uniform", "hybrid", wire, 2]
            x = float(row["bare_" + r["part"].lower()])
            count += float(r["bare_min_ohm"]) <= x <= float(r["bare_max_ohm"])
        print(wire, "bare components within trace", count, "of 11")
    for n in PEAK:
        bare = []
        full = []
        for part in "RX":
            r = next(r for r in trace if int(r["n"]) == n and r["part"] == part)
            bare.append((float(r["bare_min_ohm"]), float(r["bare_max_ohm"])))
            width = reading_width(n, part, dots)
            full.append((dots[n, part] - width, dots[n, part] + width))
        bounds = [
            (lo - b, hi - a)
            for (lo, hi), (a, b) in zip(
                admittance_bounds(full), admittance_bounds(bare), strict=True
            )
        ]
        print(
            f"n={n} ΔG and ΔB plot intervals in µS",
            [(round(lo, 2), round(hi, 2)) for lo, hi in bounds],
        )


def comparisons(table, profiles):
    volume = {
        int(r["n"]): r
        for r in read(PHYSICS / "ilic" / "loaded.csv")
        if r["drive"] == "p6" and r["level"] == "10"
    }
    for n in PEAK:
        row = volume[n]
        reference = complex(float(row["loaded_r"]), float(row["loaded_x"]))
        loading = complex(float(row["delta_g_us"]), float(row["delta_b_us"]))
        print(f"n={n} volume Z {reference:.3f} Ω, ΔY {loading:.3f} µS")
        both = ("uniform", "local-y", "graded", "fine")
        extra = ("local-y/uniform", "uniform/local-y", "graded/deep", "deep")
        for case in (*both, *extra):
            for method in ("hybrid", "boundary") if case in both else ("hybrid",):
                load = table[n, case, method, "ring", 2]
                air = table[n, case, method, "ring", 1]
                for r in (load, air):
                    for key in ("bare_r", "bare_x"):
                        if abs(float(r[key]) - float(row[key])) > 1e-5:
                            raise ValueError("bare wire changed across methods")
                print(
                    f"  {case} {method} Z {z(load):.2f}, ΔY {change(load):.3f} µS, "
                    f"air ΔY {change(air):.3f} µS, volume distance {abs(z(load) - reference):.3f} Ω"
                )
        deep = z(table[n, "deep", "hybrid", "ring", 2])
        fine = z(table[n, "fine", "boundary", "ring", 2])
        pairs = list(combinations((reference, deep, fine), 2))
        print(
            f"  Largest pairwise distance {max(abs(a - b) for a, b in pairs):.4f} Ω, "
            f"{max(1e6 * abs(1 / a - 1 / b) for a, b in pairs):.4f} µS"
        )
    reference = table[26, "uniform", "hybrid", "ring", 2]
    for key, row in table.items():
        n, case, method, wire, eps = key
        if n == 26 and eps == 2 and method == "hybrid":
            air = table[n, case, method, wire, 1]
            print(
                f"{case} {wire} shift in Z {abs(z(row) - z(reference)):.6g} Ω, "
                f"ΔY {change(row):.4f} µS, air ΔY {change(air):.4f} µS"
            )
    print(
        "Worst hybrid power mismatch with ring wire",
        max(
            abs(float(row["imbalance"]))
            for (_, _, method, wire, _), row in table.items()
            if method == "hybrid" and wire == "ring"
        ),
    )
    for r in profiles:
        print(
            r["case"],
            f"minimum profile error {float(r['error']):.3%}, "
            f"quadrature change {float(r['order_change']):.2g}",
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path, nargs="?", default=HERE)
    directory = cli.parse_args().directory
    table = records(directory)
    symbols = directory / "symbols.csv"
    figures(table, read(symbols if symbols.exists() else HERE / "symbols.csv"))
    comparisons(table, read(directory / "trace.csv"))
