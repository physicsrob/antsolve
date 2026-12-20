"""Regenerate independent terminal and field observations, one grid at a time."""

import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path

import numpy as np

from .cube import ARM, GAP_NEIGHBOR, slopes
from .geometry import Geometry, Resolution
from .solve import experiment


BASE = Resolution()
RIM = dict(rim=0.0005)
SPACING = dict(axial=12.0, local=0.085, growth=1.9)
QUADRATURE = dict(order=20, volume=18)
GRIDS = {
    "nominal": BASE,
    "rim": replace(BASE, **RIM),
    "spacing": replace(BASE, **SPACING),
    "integration": replace(BASE, **QUADRATURE),
    "fine": replace(BASE, **RIM, **SPACING, **QUADRATURE),
}
CUBES = {
    "nominal": (8, 6, 12),
    "fine": (12, 10, 18),
}


def pairs(values):
    return np.stack((values.real, values.imag), axis=-1).tolist()


def record(result):
    return {
        "impedance": pairs(result.impedance),
        "radiation": pairs(result.radiated),
        "heat": pairs(result.absorbed),
        "flux": pairs(result.flux),
        "solve_residual": float(result.residual),
    }


def save(name, g, src, air, loaded, ghost, fields):
    data = {
        "resolution": asdict(g.resolution),
        "panels": int(g.count),
        "unknowns": int(g.unknowns),
        "source": pairs(src),
        "air": record(air),
        "loaded": record(loaded),
        "transparent": record(ghost),
    }
    if fields:
        data["cubature"] = CUBES[name]
        data["cubes"] = {key: pairs(value) for key, value in fields.items()}
    path = Path(__file__).with_name(name + ".json")
    rows = [f'  "{key}": {json.dumps(value, allow_nan=False)}' for key, value in data.items()]
    path.write_text("{\n" + ",\n".join(rows) + "\n}\n")


def evaluate(name):
    g = Geometry(GRIDS[name])
    src, air, loaded, ghost = experiment(g, transparent=True)
    fields = {}
    if name in CUBES:
        arm, gap, order = CUBES[name]
        fields["arm"] = np.asarray(slopes(g, air, ARM, arm, order))
        fields["gap"] = np.asarray(slopes(g, air, GAP_NEIGHBOR, gap, order))
    save(name, g, src, air, loaded, ghost, fields)
    print("Saved", name, g.count, "panels,", g.unknowns, "unknowns", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("grids", nargs="+", choices=GRIDS)
    for grid in parser.parse_args().grids:
        evaluate(grid)
