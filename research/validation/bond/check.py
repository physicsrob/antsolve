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
    # The two published NEC-5 curves share the same measurement and
    # wire-and-patch results. Read those columns once per measurement.
    values = {}
    for r in rows(HERE.parent / "expanded" / "comparisons.csv"):
        if r["published_model"] != "NEC-5 model 1":
            continue
        place, mhz = r["case"].split(", ")
        key = place, int(mhz.removesuffix(" MHz"))
        values[key] = tuple(
            complex(float(r[t + "_re"]), float(r[t + "_im"])) for t in ("measured", "modern")
        )
    if len(values) != 16:
        raise ValueError("expected 16 box points")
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
        if key[-1] in ("full", "image"):
            if (
                int(r["full_edges"]) != int(r["unknowns"])
                or not abs(float(r["radiation_ratio"]) - 1) < 1e-3
            ):
                raise ValueError(f"full model or radiation ratio at {key}")
        elif not 0 < int(r["unknowns"]) < int(r["full_edges"]):
            raise ValueError(f"unexpected sector size at {key}")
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
        original = mean(abs(measured[k][0] - measured[k][1]) for k in keys)
        error = mean(abs(sweep[(*k, "finite")][0] - measured[k][0]) for k in keys)
        print(
            f"{position} mean absolute error, mS   wire and patches {original:.4f}   finite screen {error:.4f}"
        )
    public = read(folder / "public.csv", {"full", "image"})
    controls = read(folder / "controls.csv", {"margin", "rings", "rod", "box", "order"})
    for position, mhz in (("center", 1140), ("corner", 1180)):
        base = sweep[position, mhz, "finite"]
        full = public[position, mhz, "full"]
        if max(abs(a - b) for a, b in zip(base, full)) > 1e-6:
            raise ValueError(f"sector mismatch at {position} {mhz}")
        print(
            f"{position} {mhz} MHz, mS   finite {base[0]:.5f}   image {public[position, mhz, 'image'][0]:.5f}"
        )
        for label in ("margin", "rings", "rod", "box", "order"):
            change = controls[position, mhz, label][0] - base[0]
            print(f"  {label}    change {change:.5f} mS   {100 * abs(change / base[0]):.4g}%")
    if len(public) != 4 or len(controls) != 10:
        raise ValueError("incorrect number of controls")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    check(parser.parse_args().folder)
