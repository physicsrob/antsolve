"""Replay the box comparison from saved records using only standard Python."""

from argparse import ArgumentParser
import csv
from math import isfinite
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(f)


def reference():
    # The two NEC-5 curves share one measurement and wire-and-patch
    # result. Count each once and check against the digitized graph.
    graph = HERE.parents[2] / "compatibility" / "validation" / "evidence" / "box.csv"
    readings = {
        (r["position"], int(r["frequency_mhz"])): complex(
            float(r["G_mS_approx"]), float(r["B_mS_approx"])
        )
        for r in rows(graph)
    }
    values = {}
    for r in rows(HERE.parent / "expanded" / "comparisons.csv"):
        if r["published_model"] != "NEC-5 model 1":
            continue
        place, mhz = r["case"].split(", ")
        key = place, int(mhz.removesuffix(" MHz"))
        if key in values or r["quantity"] != "Feed admittance" or r["unit"] != "mS":
            raise ValueError(f"duplicate or mislabeled box reading at {key}")
        values[key] = tuple(
            complex(float(r[t + "_re"]), float(r[t + "_im"])) for t in ("measured", "default")
        )
        measurement, prediction = values[key]
        if measurement != readings.get(key) or not isfinite(abs(prediction)):
            raise ValueError(f"box comparison disagrees with the evidence at {key}")
    if len(values) != 16 or values.keys() != readings.keys():
        raise ValueError("expected all 16 box points")
    return values


def read(path, cases):
    records = {}
    for r in rows(path):
        key = r["position"], int(r["mhz"]), r["case"]
        if key in records or key[-1] not in cases:
            raise ValueError(f"unexpected record {key}")
        if not (
            0 < float(r["min_G_pS"]) < float("inf")
            and 0 <= float(r["exchange_S"]) < 1e-11
            and 0 <= float(r["residual"]) < 1e-9
        ):
            raise ValueError(f"failed power, reciprocity or residual check at {key}")
        edges, unknowns = int(r["full_edges"]), int(r["unknowns"])
        if key[-1] in ("full", "image"):
            if not (0 < edges == unknowns and abs(float(r["radiation_ratio"]) - 1) < 1e-3):
                raise ValueError(f"full model or radiation ratio at {key}")
        elif not 0 < unknowns < edges or r["radiation_ratio"]:
            raise ValueError(f"unexpected sector size or radiation record at {key}")
        values = [complex(float(r[t + "G_mS"]), float(r[t + "B_mS"])) for t in ("", "raised_")]
        if not all(isfinite(abs(y)) and y.real > 0 for y in values):
            raise ValueError(f"invalid admittance at {key}")
        records[key] = values
    return records


def check(folder):
    measured = reference()
    sweep = read(folder / "sweep.csv", {"finite"})
    if set(sweep) != {(*k, "finite") for k in measured}:
        raise ValueError("incorrect finite screen grid")
    for position in ("center", "corner", "both"):
        keys = [k for k in measured if k[0] == position or position == "both"]
        original = [abs(measured[k][0] - measured[k][1]) for k in keys]
        error = [abs(sweep[(*k, "finite")][0] - measured[k][0]) for k in keys]
        closer = sum(a < b for a, b in zip(error, original, strict=True))
        print(
            f"{position} mean absolute error, mS   wire and patches {mean(original):.4f}"
            f"   finite screen {mean(error):.4f}   closer at {closer}/{len(keys)}"
        )
    minimum = min(float(r["min_G_pS"]) for r in rows(folder / "sweep.csv"))
    defect = max(abs(float(r["radiation_ratio"]) - 1) for r in rows(folder / "public.csv"))
    print(f"Minimum sweep conductance {minimum:.4f} pS   worst full power defect {defect:.3g}")
    public = read(folder / "public.csv", {"full", "image"})
    controls = read(folder / "controls.csv", {"margin", "rings", "rod", "box", "order"})
    for position, mhz in (("center", 1140), ("corner", 1180)):
        base = sweep[position, mhz, "finite"]
        full = public[position, mhz, "full"]
        mismatch = max(abs(a - b) for a, b in zip(base, full, strict=True))
        if mismatch > 1e-6:
            raise ValueError(f"sector mismatch at {position} {mhz}")
        image = public[position, mhz, "image"][0]
        print(
            f"{position} {mhz} MHz, mS   finite {base[0]:.5f}   image {image:.5f}"
            f"   change {abs(full[0] - image):.5f}   sector mismatch {mismatch:.3g}"
        )
        for label in ("margin", "rings", "rod", "box", "order"):
            change = controls[position, mhz, label][0] - base[0]
            print(
                f"  {label}    change {change:.5f} mS   magnitude {abs(change):.5f} mS"
                f"   {100 * abs(change / base[0]):.4g}%"
            )
    if len(public) != 4 or len(controls) != 10:
        raise ValueError("incorrect number of controls")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    check(parser.parse_args().folder)
