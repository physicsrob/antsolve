"""Offline replay of the tank comparison, including the no-wall control."""

import csv
import itertools
import math
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
FREQUENCIES = (835, 900, 2450)
CASES = tuple(itertools.product(FREQUENCIES, ("head", "body")))


def read(path):
    with (HERE / path).open() as stream:
        yield from csv.DictReader(stream)


def key(row):
    return int(row["MHz"]), row["liquid"]


def impedance(row):
    return complex(float(row["R_ohm"]), float(row["X_ohm"]))


def scores(observed, predicted):
    r = {k: predicted[k] - observed[k] for k in CASES}
    return mean(abs(d) for d in r.values()), mean(
        abs(r[f, "body"] - r[f, "head"]) for f in FREQUENCIES
    )


def observations():
    rows = list(read("../liquid/measurements.csv"))
    assert tuple(map(key, rows)) == CASES
    return {key(r): impedance(r) for r in rows}


def tank(wall):
    rows = [
        r
        for r in read("../liquid/tank.csv")
        if (int(r["level"]), int(r["wall_mm"]), float(r["shift_mm"]), float(r["drive_mm"]))
        == (2, wall, 0.0, 2.0)
    ]
    assert tuple(map(key, rows)) == CASES
    return {key(r): impedance(r) for r in rows}


def replay(wall):
    reference = tank(wall)
    cases = ((52, 0), (26, 2), (52, 2)) + (((52, 1),) if wall else ())
    rows = list(read("wall.csv" if wall else "no-wall.csv"))
    inputs = [(key(r), (int(r["panels"]), int(r["m"]))) for r in rows]
    assert inputs == list(itertools.product(CASES, cases))
    zs = {i: {} for i in cases}
    balances = []
    for row, (k, i) in zip(rows, inputs, strict=True):
        assert int(row["wall_mm"]) == wall
        z = impedance(row)
        zs[i][k] = z
        power = [float(row[n]) for n in ("accepted_W", "sky_W", "propagating_W", "evanescent_W")]
        assert all(math.isfinite(x) and x > 0 for x in power)
        assert math.isclose(power[0], 0.5 * (1 / z).real, rel_tol=1e-10)
        balances.append(sum(power[1:]) / power[0] - 1)
    nominal = zs[52, 2]

    def worst(a, b):
        return max(abs(a[k] - b[k]) for k in CASES)

    checks = {
        "power_fraction": max(map(abs, balances)),
        "mesh_ohm": worst(nominal, zs[26, 2]),
        "other_solver_ohm": worst(zs[52, 0], reference),
        "around_tube_ohm": worst(nominal, zs[52, 0]),
    }
    if wall:
        checks["last_mode_ohm"] = worst(nominal, zs[52, 1])
    return nominal, checks


def main():
    measured = observations()
    bare, a = replay(0)
    layered, b = replay(2)
    for k in CASES:
        print(*k, *(f"{z[k]:.5f}" for z in (measured, bare, layered)))
    for n, model, tests in ((0, bare, a), (2, layered, b)):
        print(f"{n} mm  MAE and change (Ω)", *scores(measured, model), tests)
        assert tests["power_fraction"] < 1e-5
        assert tests["mesh_ohm"] < 0.2
        assert tests["other_solver_ohm"] < 0.1
    assert b["last_mode_ohm"] < 0.05


if __name__ == "__main__":
    main()
