"""Score the uniform-drive research trial separately from installed results."""

from argparse import ArgumentParser
from pathlib import Path

from ..axial.check import require
from .check import B, HERE, pair, read
from .check_loop import circle, numbers

HELD = 2.5 * B


def inputs(path):
    return [numbers(row) for row in read(path)]


def errors(routed, reference, row, *terms):
    _, loaded, shift, heat = routed
    dz = sum((pair(row, name) for name in terms), 0j)
    dh = sum(row[name + "_W"] for name in terms)
    shift += dz
    watts = (heat * abs(loaded) ** 2 + dh) / abs(loaded + dz) ** 2
    require(watts > 0 and (loaded + dz).real > 0, "corrected passivity")
    return abs(shift / reference[2] - 1), abs(watts / reference[3] - 1)


def change(row):
    return pair(row, "curve") + pair(row, "profile"), row["curve_W"] + row["profile_W"]


def score(root):
    data = circle(root / "circle.csv")
    data.update(circle(root / "holdout.csv", (HELD,)))
    sources, predictions = {}, {r: {} for r in data}
    for row in inputs(root / "source.csv"):
        radius = row["R_m"]
        require(radius in data and radius not in sources, "unexpected turn")
        require(abs(pair(row, "bare") / data[radius]["routed", 4][0] - 1) < 1e-10, "bare source")
        sources[radius] = row
    for row in inputs(root / "prediction.csv"):
        group = predictions[row["R_m"]]
        key = row["modes"], row["steps"]
        require(key not in group, "duplicate prediction")
        group[key] = row
    for radius, group in predictions.items():
        require(group.keys() == {(2, 48), (2, 96), (4, 48)}, "prediction grid")
        base, source = group[2, 48], sources[radius]
        routed, reference = data[radius]["routed", 4], data[radius]["exact", 18]
        slope = abs(pair(base, "slope") / pair(source, "slope") - 1)
        heat = abs(base["heat_W"] / source["heat_W"] - 1)
        require(max(slope, heat) < 1e-5, "projected response at air")
        terms = ("profile", "curve")
        print(f"R/b {radius / B:g}, projected air error {100 * max(slope, heat):.6g}%")
        for names in ((), ("curve",), ("profile",), terms):
            dz, dh = errors(routed, reference, base, *names)
            print(f"{'+'.join(names) or 'original'} shift {100 * dz:.6g}% heat {100 * dh:.6g}%")
        require(max(dz, dh) < 0.0025, "shift or heat outside trial target")
        for key, tolerance in [((2, 96), 1e-6), ((4, 48), 1e-4)]:
            other = group[key]
            drift = max(abs(x / y - 1) for x, y in zip(change(other), change(base), strict=True))
            print(f"{key} change in increment {100 * drift:.6g}%")
            require(drift < tolerance, "prediction refinement")


def scale(root):
    points = {0.9619744926612716, 1.01678}
    for row in inputs(root / "bend.csv"):
        x = row["x"]
        points.remove(x)
        moment = pair(row, "moment")
        require(0 < abs(moment) <= row["norm"] < 1, "current square")
        dz = (pair(row, "reference") - pair(row, "routed")) * moment
        dy = -1000 * dz / pair(row, "Z") ** 2
        require(abs(pair(row, "dZ") - dz) < 1e-13, "series perturbation")
        require(abs(pair(row, "dY_mS") - dy) < 1e-13, "admittance perturbation")
        print(f"x {x:g} corner series perturbation {dz:.7f} ohm, {dy:.7f} mS")
        require(0 < abs(dy) < 0.001, "corner influence")
    require(not points, "missing square perturbation")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path, default=HERE)
    path = cli.parse_args().path
    score(path)
    scale(path)
