"""Verify the updated guide controls without invoking a solver."""

import csv
from math import isclose, isfinite
from pathlib import Path

from ...assembly.volume.check import METRICS, number
from ...field.slab.check import LIMITS

DATA = Path(__file__).with_name("installed")
EXPERIMENTS = DATA.parents[2]


def read(name):
    with (DATA / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def placement():
    rows = read("projected.csv")
    baseline = read(EXPERIMENTS / "joint/rotation/surface/design.csv")
    if len(rows) != 4 or len(baseline) != 4:
        raise ValueError("expected four evaluations in each placement search")
    for old, raw in zip(baseline, read("previous.csv"), strict=True):
        if not all(
            isclose(float(old[k]), float(raw[k]), abs_tol=1e-10, rel_tol=1e-10) for k in old
        ):
            raise ValueError("turning off the projection should recover the old design")
    mm = 0.0
    for row in rows:
        position, added, slope = (float(row[k]) for k in ("mm", "dX_ohm", "slope_ohm_per_mm"))
        if not (
            isclose(mm, position, rel_tol=0, abs_tol=1e-10)
            and 0 <= position <= 10
            and isfinite(added)
            and 0 < slope < float("inf")
        ):
            raise ValueError("invalid Newton step")
        mm += (4.5 - added) / slope
    (fine,) = read("fine.csv")
    target, coarse = read("volume.csv")
    refined = float(fine["dX_ohm"])
    independent = float(target["dZ_im"])
    for record, n in ((target, 24), (coarse, 16)):
        if not (
            int(record["cells"]) == n
            and isclose(float(record["x_m"]), -0.075 + position * 1e-3, abs_tol=1e-12, rel_tol=0)
            and float(record["y_m"]) == 0.025
            and float(record["z_m"]) == 0.155
            and complex(float(record["eps_re"]), float(record["eps_im"])) == 2
        ):
            raise ValueError("different volume check")
        power(record, "radiated_W", "heat_W", lossless=True)
    shift = (position - float(baseline[-1]["mm"])) * 1e6
    if not (
        abs(added - 4.5) < 0.001
        and 23 < shift < 24
        and isclose(float(fine["mm"]), position, rel_tol=0, abs_tol=1e-12)
        and abs(refined - 4.5) < 0.05
        and abs(independent - 4.5) < 0.05
        and abs(independent - float(coarse["dZ_im"])) < 0.02
    ):
        raise ValueError("check placement against independent surface and volume models")
    print(
        f"Travel {position:.9f} mm, change {shift:.3f} nm. Reactance {added:.6f}, fine {refined:.6f}, volume {independent:.6f} ohm"
    )


def power(record, output, *heats, lossless=False):
    feed = float(record["feed_W"])
    terms = [float(record[k]) for k in (output, *heats)]
    if lossless and abs(terms[-1]) > 1e-8 * feed:
        raise ValueError("heat on a lossless body")
    if not (
        feed > 0
        and terms[0] > 0
        and (lossless or min(terms) > 0)
        and abs(sum(terms) / feed - 1) < 1e-3
    ):
        raise ValueError("guide power imbalance")


def compare(label, record, reference, limits):
    if reference["refinement"] != "fine":
        raise ValueError("wrong reference resolution")
    for key, limit in limits.items():
        error = 100 * abs(number(record, key) / number(reference, key) - 1)
        if not error < limit:
            raise ValueError((label, key, error))
        print(f"{label} vs volume {key} difference {error:.5f}% (limit {limit:g}%)")


def main():
    placement()
    (blocks,) = read("blocks.csv")
    if blocks["case"] != "nominal" or int(blocks["unknowns"]) != 5612:
        raise ValueError("incorrect two-block guide controls")
    power(blocks, "radiated_W", "heat_A_W", "heat_B_W")
    compare(
        "blocks",
        blocks,
        read(EXPERIMENTS / "assembly/volume/nominal.csv")[0],
        {METRICS[k][0][0]: METRICS[k][2] for k in ("dZ", "heat_A", "heat_B")},
    )
    for (case, filename), wall in zip(
        (("air", "wall.csv"), ("soil", "soil.csv")), read("wall.csv"), strict=True
    ):
        if wall["case"] != case or int(wall["unknowns"]) != 2507:
            raise ValueError("incorrect wall controls")
        power(wall, "outgoing_W", "heat_W")
        compare(
            case,
            wall,
            read(EXPERIMENTS / "field/slab" / filename)[0],
            {"dZ": LIMITS["dZ"], "dy_Z": LIMITS["dy_Z"], "heat_W": LIMITS["heat"]},
        )


if __name__ == "__main__":
    main()
