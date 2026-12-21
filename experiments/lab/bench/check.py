"""Replay the two-wire benchmark from recorded observations with Python alone."""

import argparse
from cmath import exp
import csv
import json
from math import isfinite
from pathlib import Path

from .trace import Axes, bound, trace

HERE = Path(__file__).resolve().parent
STATIONS = (1.0, 1.5, 2.0, 2.5, 3.0)
NUMERICAL = ("axial", "angular", "quadrature")
PHYSICAL = ("longer", "launch", "tight", "wide", "metal")
PROBES = ("near", "far", "up", "down")
YC = 6.33
TOLERANCE = 0.05


def number(r, name):
    return complex(r[name + "_re"], r[name + "_im"])


def reflection(y):
    return (YC - y) / (YC + y)


def read(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def close(x, y, what):
    if abs(x - y) > 1e-10:
        raise ValueError("inconsistent " + what)


def predictions(path=HERE / "predictions.csv"):
    rows = {}
    for record in read(path):
        tag = record.pop("trial")
        row = {k: float(v) for k, v in record.items()}
        if not all(isfinite(q) for q in row.values()):
            raise ValueError("nonfinite numerical record")
        if min(row[k] for k in ("residual", "common_ratio", "fit_error")) < 0:
            raise ValueError("negative diagnostic norm")
        key = (row["beta_h"], tag)
        if key in rows:
            raise ValueError("duplicate prediction")
        if row["panels"] != {"axial": 74, "longer": 108}.get(tag, 98):
            raise ValueError("unexpected geometry")
        y = complex(row["G_mS"], row["B_mS"])
        gamma = number(row, "gamma")
        close(reflection(y), gamma, "line admittance")
        close(-number(row, "B") / number(row, "A"), gamma, "wave sign")
        close(row["k"], 6.283185308 * 833.33 / 299.8, "wavenumber")
        for name, dz in (("up", -0.00318), ("down", 0.00318)):
            close(gamma * exp(-2j * row["k"] * dz), number(row, name), "reporting plane")
        p = row["accepted_W"]
        close(0.5 * (1 / number(row, "Zdrive")).real, p, "1 V source")
        if (
            p <= 0
            or row["radiated_W"] < 0
            or row["heat_W"] < 0
            or (row["heat_W"] > 0) != (tag == "metal")
        ):
            raise ValueError("nonphysical feed, radiation or loss")
        rows[key] = dict(
            row, gamma=gamma, y=y, imbalance=abs((row["heat_W"] + row["radiated_W"]) / p - 1)
        )
    expected = {(x, tag) for x in STATIONS for tag in ("nominal", *NUMERICAL, *PHYSICAL)}
    if set(rows) != expected:
        raise ValueError("missing or unexpected prediction")
    return rows


def sensitivities(rows, x):
    base = rows[x, "nominal"]
    gamma = base["gamma"]
    tests = {tag: abs(rows[x, tag]["gamma"] - gamma) for tag in (*NUMERICAL, *PHYSICAL)}
    return tests | {tag: abs(number(base, tag) - gamma) for tag in PROBES}


def controls(rows):
    maxima = {
        key: max(r[key] for r in rows.values())
        for key in ("residual", "imbalance", "fit_error", "common_ratio")
    }
    probes = [sensitivities(rows, x) for x in STATIONS]
    moves = {key: max(p[key] for p in probes) for key in probes[0]}
    return maxima, moves


def compare(rows, figure):
    result = []
    for x in STATIONS:
        values = []
        for component in ("G", "B"):
            series = figure[component]
            axes = Axes(**series["axes"])
            radius = figure["reading_px"]
            if radius < figure["dpi"] / 72:
                raise ValueError("reading tolerance below one PDF point")
            values.append(trace(axes, series["points"], x, radius))
        g, b = values
        obs = complex(g.center, b.center)
        nominal = rows[x, "nominal"]
        delta = abs(nominal["gamma"] - reflection(obs))
        radius = bound(g, b, YC)
        result.append(
            dict(
                station=x,
                observed=obs,
                predicted=nominal["y"],
                G=g,
                B=b,
                error_mS=abs(obs - nominal["y"]),
                error=delta,
                low=max(0.0, delta - radius),
                high=delta + radius,
                inside=delta <= TOLERANCE,
            )
        )
    return result


def crosscheck(rows, records, second):
    """Post-hoc checks only. Figure 2 converts the same measurement to impedance."""
    axes = Axes(**second["axes"])
    checks = []
    for row in records:
        x = row["station"]
        r, x_ohm = (trace(axes, second[name], x, second["reading_px"]) for name in ("R", "X"))
        via_z = reflection(1000 / complex(r.center, x_ohm.center))
        measured = reflection(row["observed"])
        predicted = rows[x, "nominal"]["gamma"]
        checks.append(
            dict(
                station=x,
                chart_difference=abs(measured - via_z),
                error_via_Z=abs(predicted - via_z),
                magnitude_difference=abs(abs(predicted) - abs(measured)),
                min_G_mS=min(v["G_mS"] for (phase, _), v in rows.items() if phase == x),
            )
        )
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, default=HERE / "predictions.csv")
    parser.add_argument("--controls-only", action="store_true")
    args = parser.parse_args()
    rows = predictions(args.predictions)
    maxima, moves = controls(rows)
    print("Largest residuals and relative errors over all runs")
    for k, v in maxima.items():
        print(f"  {k} {v:.5g}")
    print("Maximum absolute movement of complex reflection by trial")
    for k, v in moves.items():
        print(f"  {k} {v:.5g}")
    if args.controls_only:
        return
    records = compare(rows, json.loads((HERE / "trace.json").read_text()))
    print(
        "beta*h   measured mS         predicted mS        error mS   reflection error with reading range"
    )
    for row in records:
        status = "inside" if row["inside"] else "miss"
        print(
            f"{row['station']:4.1f}    {row['observed']:16.3f}   {row['predicted']:16.3f}"
            f"     {row['error_mS']:6.3f}        {row['error']:.4f}  [{row['low']:.4f}, {row['high']:.4f}] {status}"
        )
    for key in ("error_mS", "error"):
        rms = (sum(r[key] ** 2 for r in records) / len(records)) ** 0.5
        peak = max(r[key] for r in records)
        print(f"{key}  rms {rms:.5g}  max {peak:.5g}")
    print("Post-hoc checks on the same observations")
    for item in crosscheck(rows, records, json.loads((HERE / "figure2.json").read_text())):
        print("  ".join(f"{k}={v:.5g}" for k, v in item.items()))


if __name__ == "__main__":
    main()
