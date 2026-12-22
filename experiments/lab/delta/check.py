"""Replay quantitative checks on the stored Antsolve predictions (stdlib only)."""

from collections import Counter
import csv
from math import isfinite
from pathlib import Path
import sys

from .curves import CENTRE, Curve, HERE, MHZ, RESOLUTION, admittance, read, tracks

FULL = ("sheet", "inch", "gap", "tips4", "tips8", "eps20", "film")
OLD = HERE.parents[1] / "physics" / "jacket" / "jiao.csv"


def wide(folder, sheet):
    wings = {float(r["x"]): admittance(r) for r in read(folder / "wings.csv")}
    if len(wings) != 14 or set(wings) & set(sheet.points):
        raise ValueError("wrong baseline wing record count")
    return Curve({**wings, **sheet.points})


def write(path, records):
    with path.open("w", newline="") as handle:
        out = csv.DictWriter(handle, fieldnames=list(records[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(records)


def check(folder):
    curves = tracks(folder)
    if len(curves) != 18 or sum(len(c.x) for c in curves.values()) != 157:
        raise ValueError("incomplete case table")
    if any(curves[name].x != tuple(n / 100 for n in range(36, 52)) for name in FULL):
        raise ValueError("unexpected grid")
    sheet = wide(folder, curves["sheet"])
    rows = read(folder / "controls.csv")
    levels = Counter(int(r["level"]) for r in rows)
    if levels != Counter({1: 18, 2: 10}):
        raise ValueError("incomplete direct controls")
    power, resolution, wing, mesh, steps = [], [], [], [], []
    direct = {}
    for r in rows:
        name, x, level = r["case"], float(r["x"]), int(r["level"])
        radiated = float(r["radiated_mW"])
        heat = float(r["heat_mW"])
        work = float(r["accepted_mW"])
        if not work > heat >= 0 or not radiated > 0:
            raise ValueError("unexpected sign in power balance")
        power.append(abs((radiated + heat) / work - 1))
        key = (name, x)
        local = curves[name]
        y = admittance(r)
        if level == 1:
            if key in direct:
                raise ValueError("duplicate control")
            direct[key] = y
            if CENTRE[0] <= x <= CENTRE[1]:
                resolution.append(abs(y - local(x)))
            else:
                wing.append(abs(y - sheet(x)))
        else:
            mesh.append(abs(direct[key] - y))
        if abs(local.crossing() - x) < 1e-10:
            steps.append(abs(y.imag / local.slope(x).imag))
    if len(steps) != 16:
        raise ValueError("missing crossing controls")
    archived = []
    for row in read(OLD):
        value = curves["sheet"](float(row["length_over_lambda"]))
        part = value.real if row["component"] == "G" else value.imag
        archived.append(abs(part - float(row["finite_fem_mS"])))
    residual = []
    for part in ("base", "curves", "inch", "screen", "wings", "controls"):
        for r in read(folder / f"{part}.csv"):
            y = admittance(r)
            if not isfinite(abs(y)) or abs(float(r["accepted_mW"]) * 2 - y.real) > 1e-10:
                raise ValueError(f"invalid 1 V work in {r}")
            if abs(float(r["x"]) * MHZ - float(r["MHz"])) > 1e-9:
                raise ValueError(f"frequency discrepancy in {r}")
            residual.append(float(r["residual"]))
    limits = {
        "central interpolation (mS)": (resolution, RESOLUTION),
        "outer midpoint interpolation (mS)": (wing, RESOLUTION),
        "level 1 to 2 (mS)": (mesh, RESOLUTION),
        "crossing shift (L/lambda)": (steps, 0.0002),
        "power imbalance (fraction)": (power, 0.001),
        "equation residual": (residual, 1e-4),
        "earlier finite-element code (mS)": (archived, RESOLUTION),
    }
    for key, (values, limit) in limits.items():
        print(f"{key:35s} {len(values):3d}  max {max(values):.5g}  limit {limit:.2g}")
        if not all(isfinite(v) and 0 <= v <= limit for v in values):
            raise ArithmeticError(key)
    return curves


def crossings(curves):
    rows = []
    for name, c in curves.items():
        x = c.crossing()
        peak = c.peak() if name in FULL else None
        rows.append(
            dict(
                case=name,
                x_zero=f"{x:.8f}",
                MHz=f"{x * MHZ:.4f}",
                delta_MHz=f"{(x - curves['sheet'].crossing()) * MHZ:.4f}",
                G_zero_mS=f"{c(x).real:.5f}",
                dB_dMHz_mS=f"{c.slope(x).imag / MHZ:.6f}",
                G_044_mS=f"{c(0.44).real:.5f}",
                B_044_mS=f"{c(0.44).imag:.5f}",
                x_peak="" if peak is None else f"{peak:.7f}",
                peak_mS="" if peak is None else f"{c(peak).real:.5f}",
            )
        )
    return rows


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    expected = crossings(check(path))
    if len(sys.argv) > 2:
        write(Path(sys.argv[2]), expected)
    elif read(path / "crossings.csv") != expected:
        raise ValueError("stale crossing table")
