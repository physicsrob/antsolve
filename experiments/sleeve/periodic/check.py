"""Replay the high-frequency controls with the standard library."""

import csv
from math import sqrt
from pathlib import Path

HERE = Path(__file__).parent
LAB = HERE.parents[1] / "lab"
LENGTH, SPAN = 0.2032, 0.002
A, B = 0.0003175, 0.0018542
C = 299.8e6
K_PER_HZ = 6.283185308 / C


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def cases():
    result = {}
    for name, d, eps, x in (
        ("limit", 5.84, 2.3 - 0.01j, None),
        ("wide", 6, 3, 0.42),
        ("thin", 1.5, 2.3 - 0.01j, 0.45),
        ("weak", 6, 1.2 - 0.05j, 0.45),
        ("lossy", 6, 1 - 2.8j, 0.42),
    ):
        b = A * d
        hz = 0.08999 / (K_PER_HZ * b * sqrt(abs(eps)))
        result[name] = (LENGTH if x is None else x * C / hz, A, b, eps, hz)
    for dot in read(LAB / "independent/landmarks.csv"):
        if dot["source"] == "OSU" and dot["figure"] in {"6", "7"}:
            result["loop" + dot["x"]] = (LENGTH, A, B, 2.3, float(dot["x"]) * C / LENGTH)
    for dot in read(LAB / "eight/predictions.csv"):
        hz = float(dot["MHz"]) * 1e6
        if dot["role"] == "symbol" and K_PER_HZ * hz * B * sqrt(2.3) > 0.05:
            result["dipole" + dot["x"]] = (LENGTH, A, B, 2.3, hz)
    return result


def pair(row, key):
    return complex(row[key + "_re"], row[key + "_im"])


def compare(path):
    from math import isclose, isfinite

    from ..axial.check import require

    settings = cases()
    archive = {
        "dipole" + dot["x"]: complex(float(dot["G_mS"]), float(dot["B_mS"]))
        for dot in read(LAB / "eight/predictions.csv")
        if dot["role"] == "symbol"
    }
    data = {name: {} for name in settings}
    for row in read(path):
        name, grid = row.pop("case"), row.pop("grid")
        key = f"{name}/{grid}"
        require(name in settings and grid not in data[name], key)
        r = data[name][grid] = {k: float(v) for k, v in row.items()}
        require(all(map(isfinite, r.values())), key)
        length, a, b, eps, hz = settings[name]
        require((r["length_m"], r["metal_m"], r["outer_m"]) == (length, a, b), key)
        require(pair(r, "eps") == eps and isclose(r["MHz"] * 1e6, hz, rel_tol=1e-13), key)
        require(0.05 < K_PER_HZ * hz * b * sqrt(abs(eps)) <= 0.09, key)
        require(0 <= r["residual"] <= 1e-6, key + " residual")
        heat, work = r["heat_W"], r["accepted_W"]
        require(0 <= heat < work and (heat > 0) == (eps.imag < 0), key + " heat")
        require(isclose(r["Y_mS_re"], 2000 * work), key + " drive")
        require(isclose(heat + r["radiated_W"], work, rel_tol=1e-5), key + " power")

    for name, rows in data.items():
        grids = {"fine", "edge"}
        if name not in archive:
            grids.update(("level1", "level2"))
        if name == "limit":
            grids.add("default")
        require(set(rows) == grids, name + " grids")
        y = {g: pair(r, "Y_mS") for g, r in rows.items()}
        ref = archive[name] if name in archive else y["level2"]
        drift = abs((y["edge"] - y["fine"]) / ref)
        error = abs(y["edge"] / ref - 1)
        print(
            f"{name}: ΔY {abs(y['edge'] - ref):.6f} mS, {100 * error:.4f}%, mesh {100 * drift:.4f}%"
        )
        require(error < 1e-3 and drift < 1e-4, name + " admittance")
        if name == "limit":
            coarse = abs(y["default"] / y["level1"] - 1)
            print(f"51 panels against Maxwell level 1, {100 * coarse:.4f}%")
            require(coarse < 0.008, name + " default mesh")
        if name in archive:
            continue
        require(abs(y["level1"] / ref - 1) < 1e-4, name + " axial")
        target, routed = rows["level2"], rows["edge"]
        require(abs(pair(routed, "Fz") / pair(target, "Fz") - 1) < 1e-3, name + " field")
        require(isclose(target["heat_W"], routed["heat_W"], rel_tol=2e-3), name + " heat")


if __name__ == "__main__":
    from argparse import ArgumentParser

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path, default=HERE / "straight.csv")
    compare(cli.parse_args().path)
