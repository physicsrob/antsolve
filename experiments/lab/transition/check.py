"""Replay the archived energy checks with the standard library alone."""

import csv
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLDER = HERE.parents[1] / "physics/jacket"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def rows(name, path=HERE):
    with (path / (name + ".csv")).open() as f:
        for row in csv.DictReader(f):
            for k, x in row.items():
                if k not in ("kind", "basis"):
                    row[k] = float(x)
                    require(isfinite(row[k]), f"{name} nonfinite {k}")
            yield row


def check_limits(row):
    for key in ("air", "coated", "step"):
        low, high = row[key + "_low"], row[key + "_high"]
        require(0 < low <= high and high / low < 1.001, f"{key} interval {row}")
        if key != "step":
            require(low <= row[key + "_spectral"] <= high, f"{key} spectrum")
    require(
        row["coated_high"] < row["step_low"] and row["step_high"] < row["air_low"],
        "material monotonicity",
    )


def controls():
    old = {r["h_over_a"]: r for r in rows("transition", OLDER)}
    new = {r["h"]: r for r in rows("controls")}
    require(set(new) == set(old) and len(new) == 6, "missing transition")
    maximum = gap = 0
    for h, r in new.items():
        check_limits(r)
        for key, historic in (("air", "bare"), ("coated", "uniform")):
            require(
                r[key + "_low"] - 1e-6 <= old[h][historic] <= r[key + "_high"] + 1e-6, "archive"
            )
        coarse = old[h]["step_fem"]
        require(coarse <= r["step_high"], "prior potential lower bound")
        maximum = max(maximum, abs(r["step_low"] / coarse - 1), abs(r["step_high"] / coarse - 1))
        gap = max(gap, r["step_high"] / r["step_low"] - 1)
    require(maximum < 0.001, "prior step comparison")
    print(f"Step relative width at most {gap:.4%}, previous Poisson discrepancy ≤ {maximum:.4%}")
    print(f"h/a = 0.05  {new[0.05]['step_low']:.8f} … {new[0.05]['step_high']:.8f}")


def moving():
    table = list(rows("moving"))
    require([r["edge"] for r in table] == [-0.5, -0.25, 0, 0.25, 0.5], "edge locations")
    for r in table:
        error = max(abs(r["estimate"] / r[name] - 1) for name in ("low", "high"))
        require(abs(error - r["relative_bound"]) < 1e-12 and error < 0.001, "calibration")
        require(0 < r["low"] <= r["high"] < r["air"], "edge positivity")
    for a, b in zip(table, table[1:]):
        require(a["low"] > b["high"], "moving edge")
    first = table[0]
    print(
        f"No overlap  reduction {1 - first['high'] / first['air']:.4%} … {1 - first['low'] / first['air']:.4%}"
    )


def angular():
    data = {(r["h"], r["mode"]): r for r in rows("angular")}
    for h in (0.05, 2.0):
        prior = None
        for order in (0, 1, 4):
            r = data[h, order]
            check_limits(r)
            if prior:
                require(r["step_high"] < prior["step_low"], "angular ordering")
            prior = r
            print(f"h/a {h:g}   m {order}   {r['step_low']:.7f} … {r['step_high']:.7f}")


def matrices():
    data = {(r["kind"], r["cuts"], r["far"]): r for r in rows("matrices")}
    require(len(data) == 6, "incomplete matrix comparisons")
    for kind in ("uniform", "graded"):
        for cuts, far in ((8, 32), (32, 32), (32, 64)):
            r = data[kind, cuts, far]
            require(
                r["air_quadrature"] < 1e-9 and min(r["air_above"], r["air_below"]) >= 0,
                "bare operator",
            )
            require(
                r["least_energy"] > 0 and 0.25 <= r["low_ratio"] <= r["high_ratio"] <= 1 + 1e-10,
                "material bounds",
            )
            require(
                0 <= r["relative_bound"] < 0.01
                and 0 <= r["gap"] < 0.01
                and 0 <= r["air_gap"] < 0.01,
                "full matrix comparison",
            )
        require(r["gap"] < data[kind, 8, 32]["gap"], "final resolution")
        print(
            f"{kind}  λ {r['low_ratio']:.6f} … {r['high_ratio']:.6f}  bound {r['relative_bound']:.5%}"
        )


def spline():
    old = {r["intervals"]: r for r in rows("energy", OLDER) if r["basis"] == "rim"}
    data = {r["intervals"]: r for r in rows("spline")}
    require(set(data) == {21, 81}, "rim cases")
    for n, r in data.items():
        require(
            old[n]["local"] < 0 and abs(r["support"] - old[n]["support_over_a"]) < 1e-8, "rim basis"
        )
        for model, prior in (("air", "bare"), ("coated", "nonlocal_sheet")):
            require(r[model + "_low"] <= old[n][prior] <= r[model + "_high"], "uniform rim")
        last = 0
        for name in ("coated", "flush", "stripped", "air"):
            low, high = r[name + "_low"], r[name + "_high"]
            require(last < low <= high and high / low < 1.001, "rim ordering")
            last = high
        print(f"{n:g} intervals  flush {r['flush_low']:.8f} … {r['flush_high']:.8f}")


if __name__ == "__main__":
    controls()
    moving()
    angular()
    matrices()
    spline()
