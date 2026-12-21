"""Replay the paired surface and volume tests in protocol.md without a solver import."""

import csv
from argparse import ArgumentParser
from math import isclose, isfinite
from pathlib import Path

from ...field.slab.check import FLOORS, number
from ..volume import check as volume, currents

HERE = Path(__file__).resolve().parent
FINE = dict(nx=10, ny=1, nz=20, level=2, m=1, order=10, mutual=7, earth_order=10)
WIRE = FINE | dict(nx=8, nz=16)
GUIDE = WIRE | dict(level=1, order=8, mutual=6)
GRIDS = {
    "guide": GUIDE,
    "wire": WIRE,
    "angular": WIRE | dict(m=2),
    "fine": FINE,
    "ground": FINE | dict(earth_order=14),
    "bare": FINE,
    "bare_guide": GUIDE,
    "copper_bare": FINE,
    "copper_bare_guide": GUIDE,
    "copper_guide": GUIDE,
    "copper": FINE,
}
STEPS = (
    ("guide", "wire"),
    ("wire", "fine"),
    ("wire", "angular"),
    ("fine", "ground"),
    ("copper_guide", "copper"),
    ("bare_guide", "bare"),
    ("copper_bare_guide", "copper_bare"),
)
# Percentage limit and floor in SI units for the reference magnitude.
TARGETS = {
    "dZ": (0.5, FLOORS["dZ"]),
    "dy_Z": (1.5, FLOORS["dy_Z"]),
    "wall_W": (0.5, FLOORS["heat"]),
    "C": (1.0, 1e-7),
    **{
        start + key: value
        for start in ("base_", "")
        for key, value in (("jacket_W", (0.5, FLOORS["heat"])), ("Z", (0.1, 0)), ("D", (0.1, 1e-7)))
    },
}


def require(test, message):
    if not test:
        raise ValueError(message)


def validate(name, row):
    """Check the signs, powers, mesh and subtraction before comparing ratios."""
    require(all(map(isfinite, row.values())), f"{name} nonfinite data")
    grid = GRIDS[name]
    for key, value in grid.items():
        require(row[key] == value, f"{name} wrong {key}")
    n = 98 * grid["level"]
    x, y, z = (grid[k] for k in ("nx", "ny", "nz"))
    unknowns = n + (2 * grid["m"] + 1) * (2 * n - 1) + 12 * (x * y + y * z + x * z)
    require(row["unknowns"] == unknowns, f"{name} wrong size")
    change = number(row, "dZ")
    require(
        abs(number(row, "Z") - number(row, "base_Z") - change) < 1e-10,
        f"{name} inconsistent wall shift",
    )
    if name in ("guide", "fine"):
        require(abs(number(row, "ghost")) < 0.01 * abs(change), f"{name} transparent wall")
    errors = []
    for start in ("base_", ""):
        label = f"{name} {start}"
        impedance = number(row, start + "Z")
        plus, minus = (number(row, start + k) for k in ("nearer", "farther"))
        common, differential = (number(row, start + k) for k in ("C", "D"))
        require(abs(common - (plus + minus) / 2) < 1e-15, label + "common current")
        require(abs(differential - (plus - minus) / 2) < 1e-15, label + "differential current")
        if start:
            require(abs(common) < 1e-10, label + "reflection symmetry")
        feed = row[start + "feed_W"]
        require(
            impedance.real > 0
            and feed > 0
            and isclose((0.5 / impedance).real, feed, rel_tol=1e-10),
            label + "accepted work",
        )
        require(0 <= row[start + "residual"] < 1e-8, label + "equation residual")
        channels = dict(
            sky=True,
            prop=True,
            evan=True,
            wall=not start,
            metal=name.startswith("copper"),
            jacket="bare" not in name,
        )
        total = 0
        for key, active in channels.items():
            watts = row[start + key + "_W"]
            require(watts > 0 if active else watts == 0, label + key + " power")
            total += watts
        errors.append(abs(total / feed - 1))
    require(max(errors) < 0.001, f"{name} power imbalance")
    return max(errors)


def read(folder, name):
    with (folder / (name + ".csv")).open(newline="") as stream:
        (raw,) = csv.DictReader(stream)
    require(raw.pop("name") == name and raw.pop("centered") == "True", f"{name} grid")
    if name not in ("guide", "fine"):
        for key in ("ghost_re", "ghost_im"):
            require(raw.pop(key) == "", f"{name} unexpected air control")
    return {key: float(value) for key, value in raw.items()}


def distance(a, b, key):
    def value(row):
        return row[key] if key.endswith("_W") else number(row, key)

    limit, floor = TARGETS[key]
    scale = max(abs(value(b)), floor)
    require(scale > 0, f"zero {key} reference")
    percent = 100 * abs(value(a) - value(b)) / scale
    require(percent < limit, f"{key} changed by {percent:.5g}% (limit {limit:g}%)")
    return percent


def tolerance(name, row, surface):
    """Check one copper geometry and compare two linear predictions with actual solves."""
    require(all(map(isfinite, row.values())), f"{name} nonfinite prediction")
    require(row["unknowns"] == surface["unknowns"], f"{name} wrong mesh")
    for key in ("base_Z", "Z"):
        require(abs(number(row, key) - number(surface, key)) < 1e-7, f"{name} inconsistent {key}")
    require(
        isclose(1000 * row["dX_dwall"], surface["dy_Z_im"], rel_tol=1e-7),
        f"{name} wall derivative",
    )
    for key, step, limit in (("coat", 0.05, 0.05), ("wall", 10, 0.10)):
        prediction = row["dX_d" + key] * step
        observed = number(row, key).imag
        require(
            abs(observed - prediction) < limit * abs(prediction),
            f"{name} {key} linear prediction",
        )


def predictions(folder, rows):
    pair = []
    for name, label in (("guide", "copper_guide"), ("fine", "copper")):
        with (folder / f"tolerances-{name}.csv").open(newline="") as stream:
            (raw,) = csv.DictReader(stream)
        row = {key: float(value) for key, value in raw.items()}
        tolerance(name, row, rows[label])
        pair.append(row)
        print(
            f"Copper {name} ΔX in Ω, predicted and solved. "
            f"Insulation {0.05 * row['dX_dcoat']:+.6g}, {row['coat_im']:+.6g}. "
            f"Wall {10 * row['dX_dwall']:+.6g}, {row['wall_im']:+.6g}"
        )
    for key in ("dX_dcoat", "dX_dwall", "coat_im", "wall_im"):
        require(isclose(pair[0][key], pair[1][key], rel_tol=0.01), f"unresolved copper {key}")


def contrasts(coated, bare):
    """Return K, W_B, W_J and D of the measurement protocol, all in complex ohms."""
    k = number(coated, "base_Z") - number(bare, "base_Z")
    wb, wj = number(bare, "dZ"), number(coated, "dZ")
    return k, wb, wj, wj - wb


def relative_changes(coated, bare, heat):
    """Sign and size of the shift and heating changes for two different sources."""
    ratio = coated[heat] / bare[heat]
    return (
        abs(number(coated, "dZ") / number(bare, "dZ")) - 1,
        ratio - 1,
        ratio * bare["feed_W"] / coated["feed_W"] - 1,
    )


def interactions(rows, reference):
    vj = volume.load(reference / "volume.csv", bare=False)
    vb = volume.load(reference / "bare.csv", bare=True)
    independent = number(vj["fine"], "dZ") - number(vb["fine"], "dZ")
    for metal, pair, trial in (
        ("PEC", ("fine", "bare"), ("guide", "bare_guide")),
        ("Copper", ("copper", "copper_bare"), ("copper_guide", "copper_bare_guide")),
    ):
        k, wb, wj, effect = contrasts(*(rows[x] for x in pair))
        coarse = contrasts(*(rows[x] for x in trial))[-1]
        require(abs(effect - coarse) < 0.01 * abs(effect), f"{metal} unresolved D")
        print(f"{metal} K {k:.9f}, W_B {wb:.9f}, W_J {wj:.9f}, D {effect:.9f} Ω")
        print(f"{metal} D mesh change {100 * abs((effect - coarse) / effect):.5g}%")
        changes = relative_changes(*(rows[x] for x in pair), "wall_W")
        print(
            f"{metal} change due to insulation, |ΔZ| {changes[0]:+.4%}, "
            f"wall heat at 1 V {changes[1]:+.4%}, per accepted watt {changes[2]:+.4%}"
        )
        controls = [relative_changes(*(rows[x] for x in trial), "wall_W")]
        if metal == "PEC":
            require(abs(effect - independent) < 0.01 * abs(independent), "volume D disagreement")
            print(f"Surface vs volume D {100 * abs((effect - independent) / independent):.5g}%")
            controls.extend(relative_changes(vj[key], vb[key], "heat_W") for key in vb)
        for sample in controls:
            for value, test in zip(changes, sample, strict=True):
                require(abs(value - test) < 0.01 * abs(value), f"{metal} relative wall effect")


def check(folder=HERE, reference=volume.HERE):
    rows = {name: read(folder, name) for name in GRIDS}
    error = max(validate(name, row) for name, row in rows.items())
    print(f"Largest relative power error in {2 * len(rows)} solutions {error:.3g}")
    print("Percent changes", *TARGETS)
    for source, target in STEPS:
        try:
            errors = [distance(rows[source], rows[target], k) for k in TARGETS]
        except ValueError as exc:
            raise ValueError(f"{source} to {target} {exc}") from exc
        print(source, "to", target, *(f"{e:.5g}" for e in errors))
    for name in ("guide", "fine"):
        r = rows[name]
        print(f"{name} air wall {100 * abs(number(r, 'ghost') / number(r, 'dZ')):.5g}% of ΔZ")
    for name in ("fine", "bare"):
        r = rows[name]
        volume.check(
            reference / ("volume.csv" if name == "fine" else "bare.csv"),
            bare=name == "bare",
            surface=number(r, "dZ"),
            surface_heat=r["wall_W"],
            surface_slope=number(r, "dy_Z"),
        )
    fine = rows["fine"]
    currents.check(
        reference / "volume.csv", common=number(fine, "C"), differential=number(fine, "D")
    )
    for name in ("fine", "bare", "copper"):
        row = rows[name]
        print(
            f"{name} Z0 {number(row, 'base_Z'):.9f}, Z1 {number(row, 'Z'):.9f}, "
            f"ΔZ {number(row, 'dZ'):.9f} Ω"
        )
    interactions(rows, reference)
    predictions(folder, rows)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE)
    cli.add_argument("--reference", type=Path, default=volume.HERE)
    check(**vars(cli.parse_args()))
