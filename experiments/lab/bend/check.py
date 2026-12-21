"""Check saved controls without NumPy or SciPy."""

import csv
import math
from pathlib import Path

RADII = (4, 8, 16, 32)
CASES = {(r, m) for r in RADII for m in (0, 1)}
GRIDS = {"coarse", "radial", "angular", "exterior"}


def records(name, labels=("R", "m"), expected=CASES):
    rows = {}
    with Path(__file__).with_name(name + ".csv").open(newline="") as file:
        for raw in csv.DictReader(file):
            data = {k: (v if k == "grid" else float(v)) for k, v in raw.items()}
            key = tuple(data[k] for k in labels)
            if key in rows or any(not math.isfinite(v) for k, v in data.items() if k != "grid"):
                raise ValueError(f"bad record in {name} for {key}")
            rows[key] = data
    if rows.keys() != expected:
        raise ValueError(f"unexpected cases in {name}")
    return rows


def check():
    ref = records("reference")
    controls = records("checks")
    trim = records("refinement", ("R", "m", "grid"), {(*k, g) for k in CASES for g in GRIDS})
    relaxed = records("relaxed")
    monopole = records(
        "monopole", ("R", "modes", "order"), {(r, n, 12 * n) for r in RADII for n in (8, 16)}
    )
    maxima = {}

    def bound(name, value, tolerance):
        if not abs(value) < tolerance:
            raise ValueError(f"{name} reached {value} against tolerance {tolerance}")
        maxima[name] = max(maxima.get(name, 0), abs(value))

    for key, case in ref.items():
        c = controls[key]
        d = relaxed[key]
        if not (
            case["g_air"] > case["g_loaded"] > 0
            and case["straight"] > 0
            and c["min_exterior_eigenvalue"] > 0
        ):
            raise ValueError(f"failed positivity for {key}")
        bound("drop", case["g_air"] - case["g_loaded"] - case["drop"], 1e-13)
        for grid in GRIDS:
            for col in ("g_air", "h_air", "g_loaded", "h_loaded", "drop"):
                bound(
                    grid,
                    trim[(*key, grid)][col] - case[col],
                    math.inf if grid == "coarse" else 1e-8,
                )
        for order in (48, 96):
            for col in ("g", "h"):
                bound("Coulomb", case[col + "_air"] - c[col + str(order)], 1e-8)
        for state in ("air", "loaded"):
            energies = [c[k + "_" + state] for k in ("core", "jacket", "outside")]
            if min(energies) <= 0:
                raise ValueError(f"nonpositive energy in {state} for {key}")
            bound("work", sum(energies) - case["g_" + state], 1e-8)
            bound("residual", c["residual_" + state], 1e-8)
            for surface in ("a", "b"):
                bound("displacement", c["jump_" + surface + "_" + state], 1e-6)
        bound("slope", c["derivative"] / c["centred"] - 1, 1e-5)
        bound("slope_energy", c["derivative"] + c["jacket_loaded"] / 2.3, 1e-12)
        bound("relaxed_drop", d["air_relaxed"] - d["coated_relaxed"] - d["loading_relaxed"], 1e-13)
        bound("relaxed_refinement", d["change"], 1e-7)
        for label, state in (("air", "air"), ("coated", "loaded")):
            if not 0 < d[label + "_relaxed"] < case["g_" + state]:
                raise ValueError(f"relaxation did not lower energy in {key}")
            bound("charge", d[label + "_conservation"], 1e-8)
            bound("relaxed_jump", d[label + "_jump"], 1e-6)
            for side in ("inner", "outer"):
                if not d[label + "_min"] <= d[label + "_" + side] <= d[label + "_max"]:
                    raise ValueError(f"invalid density extrema for {key}")
    for (r, _, _), row in monopole.items():
        bound("monopole", row["g"] - relaxed[r, 0]["air_relaxed"], 1e-8)
    peak = relaxed[4, 1]
    for label, side in (("air", "outer"), ("coated", "inner")):
        bound("peak location", peak[label + "_" + side] - peak[label + "_max"], 1e-10)
    uniform = relaxed[4, 0]
    print(
        f"Coated constant-charge outer/inner ratio {uniform['coated_outer'] / uniform['coated_inner']:.6g}"
    )
    for name, value in sorted(maxima.items()):
        print(f"{name:20s} {value:.5g}")
    for k in sorted(CASES):
        p, d = ref[k], relaxed[k]
        print(
            k,
            f"vs straight {100 * (p['drop'] / p['straight'] - 1):+.5f}%, relaxation {100 * (d['loading_relaxed'] / p['drop'] - 1):+.5f}%",
        )


if __name__ == "__main__":
    check()
