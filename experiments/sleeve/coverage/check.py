"""Check physical inputs and compare the resolved meridian with the routed model."""

import csv
from argparse import ArgumentParser
from math import isclose, isfinite
from pathlib import Path

from ..axial.check import balance, far, require

HERE = Path(__file__).parent
LENGTH = 0.2032
SPAN = 0.002
RADIUS = 0.000315
OUTER = 0.00185
HZ = 0.422578 * 299.8e6 / LENGTH
EPS = 2.3 - 0.01j
# Arclength from the midpoint, exposed length at each rim, radial air layer.
CASES = {
    "bare": None,
    "flush": (0, 0, 0),
    "tips": (0, 0.004, 0),
    "centre": (0.004, 0, 0),
    "loose": (0, 0, 0.00005),
    "combined": (0.004, 0.004, 0.00005),
    "collar": (0, LENGTH / 2 - 0.002, 0.00005),
}


def pair(row, name="Z"):
    return complex(row[name + "_re"], row[name + "_im"])


def power(row, z, lossy, label):
    work, heat = row["accepted_W"], row["heat_W"]
    require(all(map(isfinite, row.values())), label + " nonfinite")
    require(0 <= heat < work and (heat > 0) == lossy, label + " heat")
    require(isclose(2 * work, (1 / z).real, rel_tol=1e-10), label + " port")
    require(row["radiated_W"] > 0 and abs(balance(row)) < 1e-5, label + " balance")


def straight(folder, method, grids):
    groups = {n: {} for n in grids}
    with (folder / f"{method}.csv").open(newline="") as f:
        for values in csv.DictReader(f):
            name, n = values.pop("case"), int(values.pop("grid"))
            label = f"{method}/{n}/{name}"
            require(n in groups and name in CASES and name not in groups[n], label + " case")
            row = groups[n][name] = {k: float(x) for k, x in values.items()}
            expected = (0, 0, 0)
            if CASES[name] is not None:
                start, strip, gap = CASES[name]
                expected = (RADIUS + gap, start, LENGTH / 2 - strip)
            require((row["inner_m"], row["start_m"], row["end_m"]) == expected, label + " cut")
            power(row, pair(row), name != "bare", label)
            require(0 <= row["residual"] < 1e-4, label + " residual")
    for grid, cases in groups.items():
        require(set(cases) == set(CASES), f"{method}/{grid} missing shapes")
    coarse, fine = groups.values()
    errors = []
    for name, target in fine.items():
        label = f"{method} refinement of {name}"
        error = abs(pair(coarse[name]) - pair(target))
        errors.append(error)
        require(error < 0.01, label + " impedance")
        require(abs(far(coarse[name]) / far(target) - 1) < 0.001, label + " field")
        require(isclose(coarse[name]["heat_W"], target["heat_W"], rel_tol=0.005), label + " heat")
    print(f"{method} maximum impedance change with refinement {1000 * max(errors):.4f} mΩ")
    return fine


def compare(folder):
    axial = straight(folder, "axial", (2, 3))
    routed = straight(folder, "routed", (12, 24))
    for name, target in axial.items():
        result = routed[name]
        error = abs(pair(result) - pair(target))
        field = abs(far(result) / far(target) - 1)
        require(error < 0.01, name + " impedance")
        require(field < 0.001, name + " field")
        if name == "bare":
            continue
        base = "bare" if name in {"flush", "collar"} else "flush"
        reference = pair(target) - pair(axial[base])
        shift = pair(result) - pair(routed[base])
        heat = result["heat_W"] / target["heat_W"] - 1
        relative = abs(shift / reference - 1)
        print(
            f"{name} – {base}   ΔZ {shift:.6f} Ω   relative error {100 * relative:.4f}%   "
            f"heat bias {100 * heat:+.4f}%   field error {100 * field:.4f}%"
        )
        require(relative < 0.01, name + " paired change")
        require(abs(heat) < 0.01, name + " heat")
    require(
        pair(routed["tips"]).imag < pair(routed["flush"]).imag < pair(routed["centre"]).imag,
        "opposite signs of cut responses",
    )


def curved(folder):
    results = {}
    with (folder / "bends.csv").open(newline="") as f:
        for values in csv.DictReader(f):
            key = int(values.pop("panels")), int(values.pop("m"))
            label = f"bend {key}"
            require(key not in results, label + " duplicate")
            row = results[key] = {k: float(x) for k, x in values.items()}
            power(row, pair(row, "coated"), True, label)
            require(row["direct_W"] > 0 and row["slope_W"] > 0, label + " heating slope")
            slope = abs(pair(row, "slope") / pair(row, "direct") - 1)
            heat = row["slope_W"] / row["direct_W"] - 1
            quad = abs(pair(row, "quadrature") / pair(row, "direct") - 1)
            print(
                f"{label}   change in field integral {100 * quad:.5f}%   "
                f"impedance slope error {100 * slope:.5f}%   heat slope bias {100 * heat:+.5f}%"
            )
            require(quad < 1e-4, label + " field quadrature")
            require(
                isclose(row["quadrature_W"], row["direct_W"], rel_tol=1e-4),
                label + " power quadrature",
            )
            require(slope < 0.001 and abs(heat) < 0.001, label + " first variation")
    require(set(results) == {(2, 1), (4, 1), (4, 2)}, "bend resolutions")
    # The two finest calculations vary only the angular order. Check
    # the change due to the actual sleeves as well as the derivative at air.
    first, second = results[4, 1], results[4, 2]
    dz1 = pair(first, "coated") - pair(first, "bare")
    dz2 = pair(second, "coated") - pair(second, "bare")
    require(abs(dz1 - dz2) < 0.001 * abs(dz2), "bend angular refinement of coating shift")
    require(isclose(first["heat_W"], second["heat_W"], rel_tol=0.001), "bend angular heating")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE)
    folder = cli.parse_args().folder
    compare(folder)
    curved(folder)
