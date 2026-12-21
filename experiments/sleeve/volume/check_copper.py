"""Compare explicit currents in copper and insulation with the reduced surface solve."""

import csv
from math import isfinite
from pathlib import Path

from ...field.slab.check import number
from ..site import check as site
from . import check as volume, currents


def read(path):
    rows = {"copper": {}, "copper_bare": {}}
    with path.open(newline="") as stream:
        for raw in csv.DictReader(stream):
            r = {key: float(value) for key, value in raw.items()}
            if not all(map(isfinite, r.values())):
                raise ValueError("nonfinite copper record")
            bare = r["b_m"] == 0.001
            name = "copper_bare" if bare else "copper"
            layer = (
                dict(b_m=0.001, jacket_re=1, jacket_im=0)
                if bare
                else dict(b_m=0.0015, jacket_re=2.3, jacket_im=-0.01)
            )
            label = "fine" if r["n"] == 8 else "cells_7"
            spec = volume.FINE | volume.GRIDS[label] | layer | dict(sigma_s_m=58e6)
            for key, expected in spec.items():
                if r[key] != expected:
                    raise ValueError(f"wrong {key} for {name}, {label}")
            if label in rows[name]:
                raise ValueError("duplicate copper record")
            volume.validate(r, bare, copper=True)
            currents.verify(r)
            rows[name][label] = r
    if any(set(group) != {"fine", "cells_7"} for group in rows.values()):
        raise ValueError("both grids and both stocks are required")
    return rows


def check(path, surface=site.HERE):
    rows = read(path)
    diffs = {}
    for name, group in rows.items():
        print(name)
        trial = site.read(surface, name)
        site.validate(name, trial)
        for key, limit in (("dZ", 1.0), ("dy_Z", 3.0), ("C", 2.0), ("D", 0.1)):
            volume.compare(group, key, number(trial, key), step=limit, limit=limit)
        volume.compare(group, "heat", trial["wall_W"], step=1, limit=1)
        volume.compare(group, "air_Z", number(trial, "base_Z"), step=0.001, limit=0.001)
        for channel in ("metal_W", "jacket_W") if name == "copper" else ("metal_W",):
            for prefix, start in (("", ""), ("bare_", "base_")):
                volume.compare(group, prefix + channel, trial[start + channel], step=0.5, limit=0.5)
        diffs[name] = {key: number(r, "dZ") for key, r in group.items()}
        diffs[name]["surface"] = number(trial, "dZ")

        # An additional, smaller contrast with respect to perfect conductivity.
        reference = "fine" if name == "copper" else "bare"
        previous = "volume.csv" if name == "copper" else "bare.csv"
        pec = volume.load(volume.HERE / previous, bare=name != "copper")
        v = diffs[name]["fine"] - number(pec["fine"], "dZ")
        s = diffs[name]["surface"] - number(site.read(surface, reference), "dZ")
        print(f"Copper minus PEC shift, surface {1000 * s:.6f}, volume {1000 * v:.6f} mΩ")

    effect = {k: w - diffs["copper_bare"][k] for k, w in diffs["copper"].items()}
    print(f"Interaction D {effect['fine']:.8f} Ω")
    for label in ("cells_7", "surface"):
        deviation = abs(effect[label] / effect["fine"] - 1)
        print(f"Interaction D versus {label} {deviation:.5%}")
        if not deviation < 0.01:
            raise ValueError("unresolved interaction between insulation and wall")


if __name__ == "__main__":
    from argparse import ArgumentParser

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path, default=volume.HERE / "copper.csv")
    check(cli.parse_args().path)
