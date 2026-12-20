"""Replay the local and global energy checks using only the standard library."""

import csv
from math import isclose, isfinite
from pathlib import Path
import sys


def check(path):
    with path.open(newline="") as source:
        data = list(csv.DictReader(source))
    cases = ("transmit", "receive", "air")
    if [(r["case"], r["body"]) for r in data] != [(c, b) for c in cases for b in "AB"]:
        raise ValueError("expected A and B for each drive and the air control")
    values = []
    for row in data:
        name, body = row.pop("case"), row.pop("body")
        if name != "receive" and row.pop("no_wave_W") != "":
            raise ValueError("unexpected plane wave")
        v = {k: float(x) for k, x in row.items()}
        if (
            not all(map(isfinite, v.values()))
            or min(v["heat_W"], v["supply_W"], v["scattered_W"]) <= 0
        ):
            raise ValueError("check power signs and finiteness")
        values.append(v)
        heat = v["heat_W"]
        for key in ("face_W", "flux18_W"):
            if not isclose(v[key], heat, rel_tol=1e-6, abs_tol=1e-17):
                raise ValueError(f"{name} {body} disagrees with {key}")
        if abs(v["flux18_W"] - heat) >= abs(v["flux10_W"] - heat):
            raise ValueError("check flux refinement")
        if name == "air" and body == "B":
            if not isclose(v["scattered_W"], heat, rel_tol=1e-5):
                raise ValueError("transparent boundary work differs from its leakage")
            print(f"Air residual {heat * 1e15:.4g} fW")
        else:
            effect = v["no_neighbour_W"] / heat - 1
            print(
                f"{name} {body} heat {heat:.6g} W, omitting neighbour changes it by {effect:+.3%}"
            )
            if name == "receive" and abs(v["no_wave_W"] / heat - 1) < 0.01:
                raise ValueError("missing incident wave was undetected")
            if abs(effect) < 0.001:
                raise ValueError("missing neighbour was undetected")
    for name, a, b in zip(cases, values[::2], values[1::2], strict=True):
        if any(a[k] != b[k] for k in ("coherent_W", "incoherent_W", "supply_W")):
            raise ValueError("inconsistent assembly totals")
        total = a["coherent_W"] + a["heat_W"] + b["heat_W"]
        error = abs(total / a["supply_W"] - 1)
        if error > 1e-7:
            raise ValueError("assembled work differs from outgoing plus absorbed power")
        omitted = a["incoherent_W"] / a["coherent_W"] - 1
        if name != "air" and abs(omitted) < 0.01:
            raise ValueError("missing interference was undetected")
        print(f"{name} relative imbalance {error:.2g}, incoherent radiation error {omitted:+.3%}")


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("power.csv"))
