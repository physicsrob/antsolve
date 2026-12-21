"""Replay the separate soil-backed prediction and its additional spatial controls."""

import argparse
import csv
from math import isclose
from pathlib import Path

from . import check

EXTRA = {
    "reflected_wall": ("wall_rx", "wall_ry", "wall_rz"),
    "reflected_wire": ("wire_rx", "wire_around"),
    "reflected_table": ("radial", "tail", "table_height", "table_ratio"),
}
FLUX = ("sky_W", "ground_prop_W", "ground_evan_W")


def validate(row):
    check.validate(row)
    eps = 13 - 1j * 59.96 * (299.8 / 7.1) * 0.005
    if abs(check.number(row, "soil") - eps) > 1e-12:
        raise ValueError("wrong soil model")
    for prefix in ("", "bare_"):
        powers = [float(row[prefix + k]) for k in FLUX]
        feed = float(row[prefix + "feed_W"])
        if min(*powers, feed) <= 0:
            raise ValueError("power signs")
        if prefix:
            if not isclose(feed, (0.5 / check.number(row, "air_Z")).real, rel_tol=1e-10):
                raise ValueError("bare work disagrees with bare impedance")
            balance = (sum(powers) - feed) / feed
            if abs(balance) >= 1e-3 or not isclose(
                balance, float(row["bare_imbalance"]), abs_tol=1e-12
            ):
                raise ValueError("check bare sky and soil flux")
        elif not isclose(sum(powers), float(row["radiated_W"]), rel_tol=1e-12):
            raise ValueError("check the three outgoing powers")


def verify(rows):
    if set(rows) != {"fine", *check.AXES, *EXTRA}:
        raise ValueError("missing soil controls")
    base = {tag: row for tag, row in rows.items() if tag not in EXTRA}
    check.verify_axes(base)
    fine = rows["fine"]
    for tag, row in rows.items():
        validate(row)
        changed = {label for label, keys in EXTRA.items() if any(row[k] != fine[k] for k in keys)}
        if changed != ({tag} if tag in EXTRA else set()):
            raise ValueError("soil control changes a second input")
        if tag in EXTRA and any(row[k] != fine[k] for axis in check.AXES.values() for k in axis):
            raise ValueError("a reflected control also changed the direct operator")
    for label, limit in check.LIMITS.items():
        largest, cause = max((check.compare(row, fine)[label], tag) for tag, row in rows.items())
        print(f"{label} maximum change {largest:.5f}% on {cause}, limit {limit / 2:.2f}%")
        if largest >= limit / 2:
            raise AssertionError("unresolved soil-wall prediction")


def replay(folder):
    rows = check.load(folder / "soil.csv")
    verify(rows)
    fine = rows["fine"]
    check.verify_controls(folder / "soil-controls.csv", fine)
    with (folder / "soil-power.csv").open(newline="") as stream:
        (power,) = csv.DictReader(stream)
    validate(fine | power)
    for prefix in ("", "bare_"):
        for key in FLUX:
            tag = prefix + key
            error = abs(float(power[tag]) / float(fine[tag]) - 1)
            print(f"{tag} power quadrature change {100 * error:.4g}%")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--folder", default=check.HERE, type=Path)
    replay(cli.parse_args().folder)
