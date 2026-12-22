"""Replay revised predictions against the original laboratory observations.

Write a complete comparison table to stdout. Only the predeclared Antsolve
cells change. Keep the original Antsolve prediction and its model alongside.
"""

import csv
import math
from pathlib import Path
from statistics import mean
import sys

BASE = Path(__file__).resolve().parents[1]
LOOP = "Ohio State via Stearns"
BLOCK = "Tulyathan"
ROD = "Mann"
TANK = "SPEAG 2013"
BOX = "Bhattacharya et al. via Burke"
CHANGED = {LOOP: 6, BLOCK: 13, ROD: 12, TANK: 9, BOX: 32}


def read(path):
    with (BASE / path).open() as f:
        return list(csv.DictReader(f))


def unique(rows, key):
    out = {key(row): row for row in rows}
    if len(out) != len(rows):
        raise ValueError("duplicate comparison input")
    return out


def update(row, model, value):
    z = complex(value)
    measured = complex(float(row["measured_re"]), float(row["measured_im"] or 0))
    if not math.isfinite(abs(z)) or (not row["measured_im"] and z.imag):
        raise ValueError(f"invalid prediction for {row['case']}")
    return dict(
        row,
        default_model=model,
        default_re=str(z.real),
        default_im=str(z.imag) if row["measured_im"] else "",
        default_abs_difference=str(abs(z - measured)),
    )


def roundloop(row, solves):
    jacket = row["source"] == LOOP
    load = "jacket" if jacket else row["case"].split(",")[0]
    name = "round square loop"
    if load == "jacket":
        name += " with continuous insulation"
    elif load != "empty":
        name += " with finite block"
    q = row["quantity"]
    if q in ("G", "B"):
        x = float(row["case"].split()[-1])
        (marker,) = (
            r
            for r in solves
            if r["load"] == load and r["role"] == q and abs(float(r["x"]) - x) < 5.01e-7
        )
        return update(row, name, float(marker[q + "_mS"]))

    def resonance(material):
        (zero,) = (r for r in solves if r["load"] == material and r["role"] == "zero")
        if abs(float(zero["B_mS"])) > 0.005:
            raise ValueError(f"unresolved susceptance crossing for {material}")
        return float(zero["x"])

    if q.startswith("Falling B zero"):
        return update(row, name, resonance(load))
    if q == "Resonance shift":
        return update(row, name, 100 * (resonance(load) / resonance("empty") - 1))
    raise ValueError(q)


def screen(row, rods):
    height, frequency = row["case"].split(", ")
    rod = rods[int(height.removesuffix(" mm"))]
    if rod["case"] != "square" or float(rod["MHz"]) != float(frequency.removesuffix(" MHz")):
        raise ValueError(f"incorrect screen geometry for {row['case']}")
    return update(row, "round tube on a 1.22 m square sheet", float(rod["image_R_ohm"]))


def tank(row, solutions):
    frequency, liquid = row["case"].split(", ")
    f = int(frequency.removesuffix(" MHz"))
    if liquid == "body minus head":
        z = solutions[f, "body"] - solutions[f, "head"]
    else:
        z = solutions[f, liquid]
    return update(row, "round tube, 2 mm tank wall over liquid", z)


def bonded(row, predictions):
    position, frequency = row["case"].split(", ")
    sol = predictions[position, int(frequency.removesuffix(" MHz"))]
    if sol["case"] != "finite":
        raise ValueError("expected the finite sheet in the box sweep")
    # The raised drive is a control with a different excitation.
    y = complex(float(sol["G_mS"]), float(sol["B_mS"]))
    return update(row, "bonded tube on box and 780 mm sheet", y)


def comparison():
    from ..wall.check import replay

    loops = [r for r in read("roundloops/solves.csv") if r["variant"] == "main"]
    rods = unique(read("square/predictions.csv"), lambda r: int(r["height_mm"]))
    boxes = unique(read("bond/sweep.csv"), lambda r: (r["position"], int(r["mhz"])))
    liquid, _ = replay(2)
    if len(boxes) != 16 or len(rods) != 12:
        raise ValueError("incomplete sweep")
    archive = read("expanded/comparisons.csv")
    seen = dict.fromkeys(CHANGED, 0)
    rows = []
    for row in archive:
        source = row["source"]
        current = row
        if source in CHANGED:
            seen[source] += 1
            if source in (LOOP, BLOCK):
                current = roundloop(row, loops)
            elif source == ROD:
                current = screen(row, rods)
            elif source == TANK:
                current = tank(row, liquid)
            elif source == BOX:
                current = bonded(row, boxes)
        previous = {
            f"previous_{key}": value for key, value in row.items() if key.startswith("default_")
        }
        rows.append(current | previous)
    if seen != CHANGED or len(archive) != 487:
        raise ValueError(f"wrong original cohort {seen}")
    return rows


def errors(rows, columns=("nec2", "opennec", "previous_default", "default")):
    """Keep unevaluable models blank. Omission controls retain their model label."""

    def result(column):
        values = [r[column + "_abs_difference"] for r in rows]
        return None if "" in values else mean(map(float, values))

    return tuple(map(result, columns))


def write(rows):
    stream = csv.DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    stream.writeheader()
    stream.writerows(rows)


if __name__ == "__main__":
    write(comparison())
