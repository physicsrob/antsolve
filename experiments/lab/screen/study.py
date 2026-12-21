"""Solve the fixed finite-disk cases and preserve all image controls."""

from argparse import ArgumentParser
import csv
from math import exp, pi, sqrt
from pathlib import Path
from time import process_time

from experiments.lab.coax.fixture import ETA, Fixture

from .curve import GRID, PLOTS, RADII, SHIELD, crossing, value
from .disk import Disk


def calculate(radius, x_values, *, level=1, reach=1.0, shield=0, check_root=False):
    model = Disk(radius / 1000, level, reach, shield / 1000)
    cases = ("shield",) if shield else ("image", "disk")
    for case in cases:
        curve = {}

        def solve(x, kind):
            result = model.solve(x, infinite=case == "image")
            return dict(
                radius_mm=radius,
                case=case,
                level=level,
                reach=reach,
                kind=kind,
                x=x,
                **result,
            )

        for x in x_values:
            row = solve(x, "sample")
            curve[x] = value(row)
            yield row
        if check_root:
            yield solve(crossing(curve), "crossing")
            if radius == RADII[0]:
                for x in PLOTS:
                    yield solve(x, "reading")


def sweep():
    for radius in RADII:
        yield from calculate(radius, GRID, check_root=True)
    yield from calculate(RADII[0], GRID, shield=SHIELD, check_root=True)


def group(test, radius, points, *, level=1, reach=1.0, shield=0, wall=None):
    geometry = None if wall is None else Fixture(wall=wall)
    model = Disk(radius / 1000, level, reach, shield / 1000, geometry=geometry)
    cases = ("shield",) if shield else ("image", "disk")
    for case in cases:
        for x in points:
            result = model.solve(x, infinite=case == "image", observe_shield=bool(shield))
            yield dict(
                test=test,
                case=case,
                radius_mm=radius,
                wall_mm=model.geo.wall * 1000,
                x=x,
                level=level,
                reach=reach,
                return_re=result.pop("return_re", ""),
                return_im=result.pop("return_im", ""),
                **result,
            )


def controls():
    center = RADII[0]
    fixture = Fixture()
    narrow = fixture.pin * exp(50 * 2 * pi * sqrt(fixture.fill) / ETA)
    for test, wall in (("narrow", narrow), ("wide", 2 * fixture.wall)):
        yield from group(test, center, (0.42, 0.43), wall=wall)
    yield from group("boundary", center, (0.42, 0.46), reach=1.35)
    yield from group("boundary", center, (0.42,), reach=1.35, shield=SHIELD)
    yield from group("mesh", center, (0.42, 0.43), level=2)
    yield from group("mesh", center, (0.42,), level=2, shield=SHIELD)
    for radius in RADII[1:]:
        yield from group("mesh", radius, (0.42,), level=2)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("part", choices=("sweep", "controls"))
    cli.add_argument("target", type=Path)
    args = cli.parse_args()
    args.target.parent.mkdir(parents=True, exist_ok=True)
    t = process_time()
    with args.target.open("x", newline="") as handle:
        writer = None
        for row in sweep() if args.part == "sweep" else controls():
            if writer is None:
                writer = csv.DictWriter(handle, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            handle.flush()
            print(
                f"{row['case']:6} R={row['radius_mm']} x={row['x']:.8f} "
                f"Y={value(row):.6f} mS balance={row['balance']:.2g} "
                f"elapsed CPU {process_time() - t:.1f} s",
                flush=True,
            )


if __name__ == "__main__":
    main()
