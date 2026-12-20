"""Blind offset prediction and fixed-geometry controls."""

import argparse
import csv
from pathlib import Path

import numpy as np

from . import model, sheet

N, M = 96, 2
GRID = sheet.knots(40)
H = 0.000125
QUAD = dict(axial=144, around=8, order=4)
AUDIT = dict(axial=176, around=10, order=6)
CONTROLS = {"prediction": (N, M), "axial64": (64, M), "angular1": (N, 1), "mean": (N, 0)}
KEYS = ("Z", "P", "Q", "dZ", "dP", "dQ")


def row(label, value, derivative, power):
    record = {"case": label}
    for key, v in zip(KEYS, np.r_[value, derivative], strict=True):
        record[key + "_re"] = v.real
        record[key + "_im"] = v.imag
    record["feed_W"], record["radiated_W"] = power
    record["last"] = int(label not in {"prediction", "mean", "half"})
    return record


def crossing():
    """Refine the feed projection and the edge crossing, along with their mirrors."""

    def split(i, j):
        mid = (GRID[:-1] + GRID[1:]) / 2
        return np.sort(np.r_[GRID, mid[[i, j]]])

    fine = model.Model(split(10, 19), split(0, 4), N, M)
    base, plus, minus = (fine.solve(model.GAP + s * H, **QUAD)["prediction"] for s in (0, 1, -1))
    derivative = (plus.observe() - minus.observe()) / (2 * H)
    return row("crossing", base.observe(), derivative, base.power())


def evaluate(audit=False):
    fine = model.Model(GRID, GRID, N, M, order=16 if audit else 12)
    coarse = {}
    if not audit:
        inner = np.delete(GRID, np.arange(1, 12, 2))
        outer = np.delete(GRID, np.arange(13, 20, 2))
        for name, y, z in [
            ("strip_y", inner, GRID),
            ("strip_z", GRID, inner),
            ("rim", outer, outer),
            ("half", GRID[::2], GRID[::2]),
        ]:
            coarse[name] = (model.Model(y, z, N, M), sheet.prolongation(GRID, GRID, y, z))
    values = {}
    for step in ([0, -1, 1] if audit else [0, -1, 1, -2, 2]):
        print("audit" if audit else "base", "shift in mm", 1000 * step * H, flush=True)
        gap = model.GAP + step * H
        if audit:
            solutions = {"quadrature": fine.solve(gap, **AUDIT)["prediction"]}
        elif abs(step) == 2:
            solutions = fine.solve(gap, **QUAD)
        else:
            c = model.mutual(N, M, GRID, GRID, gap, **QUAD)
            solutions = fine.solve(gap, controls=CONTROLS, coupling=c)
            for name, (sub, p) in coarse.items():
                solutions[name] = sub.solve(gap, coupling=c @ p)["prediction"]
            del c
        values[step] = {name: s.observe() for name, s in solutions.items()}
        if step == 0:
            power = {name: s.power() for name, s in solutions.items()}

    def measurement(name, label, count):
        derivative = (values[count][name] - values[-count][name]) / (2 * count * H)
        return row(label, values[0][name], derivative, power[name])

    for name in values[0]:
        yield measurement(name, name, 1)
    if not audit:
        yield measurement("prediction", "step250um", 2)


def summarize(rows):
    def vector(r):
        return np.array([complex(float(r[k + "_re"]), float(r[k + "_im"])) for k in KEYS])

    def norms(v):
        return np.array([np.linalg.norm(x) for x in np.split(v, (1, 3, 4))])

    ref = vector(next(r for r in rows if r["case"] == "prediction"))
    print("Prediction Z, P, Q, dZ, dP, dQ", ref)
    print("Percent change in Z, F, dZ, dF and fractional power discrepancy")
    for r in rows:
        errors = 100 * norms(vector(r) - ref) / norms(ref)
        imbalance = float(r["radiated_W"]) / float(r["feed_W"]) - 1
        print(f"{r['case']:14}", errors, imbalance)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--read", action="store_true", help="summarize existing results")
    args = p.parse_args()
    path = args.out / "results.csv"
    if args.read:
        with path.open(newline="") as f:
            rows = list(csv.DictReader(f))
    else:
        rows = [*evaluate(), *evaluate(audit=True), crossing()]
        args.out.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    summarize(rows)


if __name__ == "__main__":
    main()
