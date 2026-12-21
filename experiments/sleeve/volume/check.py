"""Replay volume refinements and compare an optional surface result at the same 1 V drive."""

import argparse
import csv
from math import isclose, isfinite
from pathlib import Path

from ...field.slab import check as slab

HERE = Path(__file__).resolve().parent
FINE = dict(
    n=8,
    wire_level=2,
    wire_angular=1,
    wire_order=10,
    px=12,
    py=6,
    pz=10,
    mutual_axial=8,
    mutual_angular=8,
    mutual_ratio=1.5,
    self_order=8,
    hz=7.1e6,
    a_m=0.001,
    x_m=0,
    y_m=0.301,
    z_m=2.5,
    width_m=1.2,
    thickness_m=0.15,
    height_m=2.4,
    epsilon_re=4,
    epsilon_im=-0.2,
    soil_re=13,
    soil_im=-59.96 * (299.8 / 7.1) * 0.005,
)
GRIDS = {"fine": {}, "cells_6": dict(n=6), "cells_7": dict(n=7)}
CONTROLS = dict(
    cell_rule=dict(self_order=7), sampling=dict(px=10, py=5, pz=8), wire_axial=dict(wire_level=1)
)


def validate(row, bare, *, copper=False):
    """Check both solutions, including jacket dissipation with and without the wall."""
    z0, z = slab.number(row, "air_Z"), slab.number(row, "wall_Z")
    if abs(z - z0 - slab.number(row, "dZ")) > 1e-10:
        raise ValueError("inconsistent loaded-minus-unloaded impedance")
    if not (0 <= row["residual"] < 1e-8 and 0 <= row["reaction_error_ohm"] < 1e-7):
        raise ValueError("check coupled residual and reciprocal impedance change")
    heat = row["heat_W"]
    if heat <= 0 or not isclose(heat, row["extinction_W"] - row["scattered_W"], rel_tol=1e-7):
        raise ValueError("wall heating disagrees with the local work check")
    for prefix, impedance in (("bare_", z0), ("", z)):
        accepted = row[prefix + "feed_W"]
        if accepted <= 0 or not isclose(accepted, (0.5 / impedance).real, rel_tol=1e-10):
            raise ValueError("check accepted work at 1 V peak")
        jacket = row[prefix + "jacket_W"]
        if jacket < 0 or (jacket == 0) != bare:
            raise ValueError("check jacket heat")
        flux = [row[prefix + key] for key in ("sky_W", "ground_prop_W", "ground_evan_W")]
        if min(flux) <= 0 or (not prefix and not isclose(sum(flux), row["radiated_W"])):
            raise ValueError("check upward and downward power")
        metal = row[prefix + "metal_W"] if copper else 0
        if copper and (metal <= 0 or not 0 <= row[prefix + "work_error"] < 1e-9):
            raise ValueError("check copper heat and sampled work")
        balance = (sum(flux) + jacket + metal + (0 if prefix else heat) - accepted) / accepted
        if abs(balance) >= 1e-3 or not isclose(balance, row[prefix + "imbalance"], abs_tol=1e-12):
            raise ValueError("unbalanced power")


def load(path, *, bare):
    coating = (
        dict(b_m=0.001, jacket_re=1, jacket_im=0)
        if bare
        else dict(b_m=0.0015, jacket_re=2.3, jacket_im=-0.01)
    )
    expected = GRIDS | ({} if bare else CONTROLS)
    rows = {}
    with path.open(newline="") as stream:
        for raw in csv.DictReader(stream):
            name = raw.pop("refinement")
            if name not in expected or name in rows:
                raise ValueError(f"unexpected or duplicate refinement {name}")
            row = {key: float(value) for key, value in raw.items()}
            if not all(map(isfinite, row.values())):
                raise ValueError("nonfinite data")
            for key, value in (FINE | coating | expected[name]).items():
                if row[key] != value:
                    raise ValueError(f"wrong {key} in {name}")
            validate(row, bare)
            rows[name] = row
    if rows.keys() != expected.keys():
        raise ValueError(f"missing controls {sorted(expected.keys() - rows.keys())}")
    return rows


def compare(rows, key, trial=None, *, step=None, floor=0, limit=None):
    """Apply the mesh and cross-method thresholds to the same signed quantity."""
    if step is None:
        limit = slab.LIMITS[key]
        step = limit / 2
        floor = slab.FLOORS[key]

    def value(row):
        if key == "heat":
            return row["heat_W"]
        return row[key] if key.endswith("_W") else slab.number(row, key)

    reference = value(rows["fine"])
    scale = max(abs(reference), floor)
    shift, cause = max(
        (100 * abs(value(row) - reference) / scale, name) for name, row in rows.items()
    )
    print(f"Volume {key} = {reference:.10g}, largest change {shift:.5f}% on {cause}")
    if not shift < step:
        raise AssertionError(f"unresolved {key} on the volume calculation")
    if trial is not None:
        error = 100 * abs(trial - reference) / scale
        print(f"Surface vs volume {key} difference {error:.5f}% (limit {limit:g}%)")
        if not error < limit:
            raise AssertionError(f"surface {key} outside the declared tolerance")


def check(path, *, bare=False, surface=None, surface_heat=None, surface_slope=None):
    rows = load(path, bare=bare)
    if bare:
        old = slab.load(slab.HERE / "soil.csv")["wire_angular"]
        for key, tolerance in (("air_Z", 1e-5), ("dZ", 1e-7), ("dy_Z", 1e-6)):
            if abs(slab.number(rows["fine"], key) - slab.number(old, key)) >= tolerance:
                raise ValueError(f"uncoated {key} differs from the archived soil solution")
        if not isclose(rows["fine"]["heat_W"], float(old["heat_W"]), rel_tol=1e-7):
            raise ValueError("uncoated wall heat differs from the archived soil solution")
    compare(rows, "dZ", surface)
    compare(rows, "heat", surface_heat)
    compare(rows, "dy_Z", surface_slope)
    if not bare:
        for key in ("air_Z", "wall_Z"):
            compare(rows, key, step=0.1)
        for key in ("bare_jacket_W", "jacket_W"):
            compare(rows, key, step=0.5)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path)
    cli.add_argument("--bare", action="store_true", help="check an uncoated run")
    cli.add_argument("--surface", type=complex, help="complex loaded-minus-unloaded impedance in Ω")
    cli.add_argument("--surface-heat", type=float, help="wall heat in W at 1 V peak")
    cli.add_argument("--surface-slope", type=complex, help="complex wall motion slope in Ω/m (+y)")
    args = cli.parse_args()
    if args.path is None:
        args.path = HERE / ("bare.csv" if args.bare else "volume.csv")
    check(**vars(args))
