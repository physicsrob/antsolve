"""Replay the closed-loop controls using the standard library."""

from argparse import ArgumentParser
from itertools import product
from math import isclose, isfinite, pi, sqrt
from pathlib import Path

from ..axial.check import require
from .check import B, HERE, LENGTH, pair, read


def numbers(row):
    result = {key: float(value) for key, value in row.items()}
    require(all(map(isfinite, result.values())), "nonfinite data")
    return result


def air(path):
    expected = {
        ("coarse", "base"): (34, 8),
        ("main", "base"): (62, 10),
        ("main", "dense"): (62, 10),
    }
    data = {}
    for row in read(path):
        key = row.pop("mesh"), row.pop("rule")
        r = numbers(row)
        require((r["panels"], r["order"]) == expected.pop(key), "air mesh")
        require(r["m"] == 1 and r["x"] == 1.01678 and r["Z_re"] > 0, "air control")
        slope, integral = pair(r, "slope"), pair(r, "integral")
        require(min(r["heat_W"], r["integral_W"]) > 0, "air heat derivative")
        dz, dh = abs(slope / integral - 1), abs(r["heat_W"] / r["integral_W"] - 1)
        print(f"{key} slope {100 * dz:.5f}%, heat {100 * dh:.5f}%")
        require(max(dz, dh) < 0.0005, "first variation")
        data[key] = r
    require(not expected, "missing air controls")
    base, dense = data["main", "base"], data["main", "dense"]
    for prop in ("slope", "Z"):
        require(pair(base, prop) == pair(dense, prop), "same air solution")
    require(base["heat_W"] == dense["heat_W"], "same heat derivative")
    dz = abs(pair(base, "integral") / pair(dense, "integral") - 1)
    dh = abs(base["integral_W"] / dense["integral_W"] - 1)
    print(f"Air quadrature slope {100 * dz:.6f}%, heat {100 * dh:.6f}%")
    require(max(dz, dh) < 1e-6, "air quadrature")
    coarse = data["coarse", "base"]
    require(abs(pair(coarse, "slope") / pair(base, "slope") - 1) < 0.001, "air slope mesh")
    require(abs(coarse["heat_W"] / base["heat_W"] - 1) < 0.001, "air heat mesh")


def far(path):
    rays = {tuple(x / sqrt(3) for x in p) for p in product((-1, 1), repeat=3)}
    rays.update(p for p in product((-1, 0, 1), repeat=3) if sum(map(abs, p)) == 1)
    errors = []
    for row in read(path):
        key = tuple(row.pop(k) for k in ("case", "station", "field", "gap_over_b"))
        require(key == ("loop", "far", "E", ""), "far measurement")
        r = numbers(row)
        rays.remove(tuple(r[k] for k in "xyz"))
        require(min(r["magnitude"], r["jacket"]) > 0, "unresolved far direction")
        require(isclose(r["relative"] * r["magnitude"], r["delta"]), "field normalization")
        require(0 <= r["quadrature"] < 1e-10 and r["relative"] >= 0, "far quadrature")
        errors.append(r["relative"])
    require(not rays, "missing far directions")
    print(f"Maximum field projection error {100 * max(errors):.6f}%")
    require(max(errors) < 0.00015, "field projection")


def circle(path, radii=(1.5 * B, 2 * B, 3 * B, LENGTH / (2 * pi))):
    grids = {"exact": {10: 24, 18: 40}, "routed": {2: 8, 4: 12}}
    data = {radius: {} for radius in radii}
    for row in read(path):
        method = row.pop("method")
        r = numbers(row)
        modes = r["modes"]
        require(r["order"] == grids[method][modes], "torus quadrature")
        group = data[r["R_m"]]
        require((method, modes) not in group, "duplicate torus control")
        bare, loaded, heat = pair(r, "bare"), pair(r, "loaded"), r["heat_W"]
        require(min(heat, r["bare_W"], r["loaded_W"]) > 0, "torus passivity")
        for z, power in ((bare, r["bare_W"]), (loaded, r["loaded_W"] + heat)):
            require(isclose((0.5 / z).real, power, rel_tol=1e-8), "torus power")
        group[method, modes] = (bare, loaded, loaded - bare, heat)
    for radius, group in data.items():
        for method, (coarse, fine) in grids.items():
            a, b = group[method, coarse], group[method, fine]
            drift = max(abs(x / y - 1) for x, y in zip(a, b, strict=True))
            print(f"R/b {radius / B:g} {method} refinement {100 * drift:.6g}%")
            tolerance = 1e-7 if method == "exact" else 5e-4
            require(drift < tolerance, f"{method} refinement")
        exact, routed = group["exact", 18], group["routed", 4]
        errors = [abs(x / y - 1) for x, y in zip(routed, exact, strict=True)]
        print("Air, loaded, shift, heat", *(f"{100 * v:.6g}%" for v in errors))
        require(errors[0] < 1e-8 and errors[1] < 3e-4, "torus impedances")
        # A small total error can conceal a large error in the jacket effect.
        tolerance = 0.20 if radius <= 3 * B else 0.01
        require(max(errors[2:]) < tolerance, "torus coating")
        require(abs(routed[2]) < abs(exact[2]) and routed[3] < exact[3], "sign of bias")
    return data


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path, default=HERE)
    path = cli.parse_args().path
    air(path / "air.csv")
    far(path / "far.csv")
    circle(path / "circle.csv")
