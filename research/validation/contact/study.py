"""Replay the two QEX comparisons and vary the construction and numerical assumptions."""

import argparse
import csv
import sys
from dataclasses import replace
from pathlib import Path


from .model import FOOT, Fixture, Grid, solve

# QEX Mar/Apr 2009, Part 3, Table 1, segment one. Keyed by count at
# the surface, then elevation (inches) with four wires.
COUNTS = {4: 137 + 14.9j, 8: 85.5 + 8j, 16: 56.1 + 6.2j, 32: 42.9 + 2.1j, 64: 39.7 - 1.2j}
HEIGHTS = {6: 43 + 6.4j, 12: 40.6 + 0.08j, 48: 34.8 - 9.7j}
# QEX Jan/Feb 2009, Part 2, Table 2. Keyed by radial length in feet.
LENGTHS = {33: 135 + 28j, 30: 108 + 55j, 27: 83 + 51j, 24: 67 + 37j, 21: 60 + 22j, 18: 57 + 8j}


def elevated(inches):
    f = Fixture()
    return replace(f, lift_m=inches * FOOT / 12 - f.height)


def predictions():
    for count, z in COUNTS.items():
        yield "count", Fixture(), Grid(), count, z
    for height, z in HEIGHTS.items():
        yield "height", elevated(height), Grid(), 4, z
    for length, z in LENGTHS.items():
        f = Fixture(vertical_m=34 * FOOT, radial_m=length * FOOT)
        yield "length", f, Grid(), 4, z


def controls():
    for inches in HEIGHTS:
        yield "elevated_air", replace(elevated(inches), jacket=1), Grid(), 4, None
        yield "isolated", elevated(inches), Grid(isolated=True), 4, None
    for key, inputs in [
        ("thin", dict(sleeve_m=0.00025)),
        ("thick", dict(sleeve_m=0.00075)),
        ("air", dict(jacket=1)),
        ("copper", dict(copper=True)),
        ("high_eps", dict(jacket=4)),
        ("jacket_loss", dict(jacket=2.3 - 0.046j)),
        ("other_soil", dict(ground=(13, 0.005))),
        ("short_drive", dict(drive_m=0.05)),
        ("small_hub", dict(hub_m=0.025)),
        ("large_hub", dict(hub_m=0.1)),
        ("long_radial", dict(radial_m=33.5 * FOOT)),
    ]:
        yield key, Fixture(**inputs), Grid(), 4, None
    for mm in [0.1, 0.5, 2, 10, 50]:
        yield "clearance", Fixture(lift_m=mm * 0.001), Grid(), 4, None
    # The same gaps as the independent current profiles, before and after trimming.
    for mm in [0.5, 2, 10]:
        for feet in [33, 27]:
            f = Fixture(vertical_m=34 * FOOT, radial_m=feet * FOOT, lift_m=mm * 0.001)
            yield "trim_clearance", f, Grid(), 4, None


def numerical():
    for n in [16, 32, 128]:
        yield "mesh", Fixture(), Grid(n), 4, None
    for order in [0, 16, 64]:
        yield "angular", Fixture(), Grid(angular=order), 4, None
    yield "transform", Fixture(), Grid(transform=14), 4, None
    yield "quadrature", Fixture(), Grid(order=10), 4, None
    yield "table", Fixture(), Grid(fine=True), 4, None
    yield "many", Fixture(), Grid(32), 64, None
    yield "many", Fixture(), Grid(96), 64, None
    yield "many_quadrature", Fixture(), Grid(order=9), 64, None
    yield "elevated", elevated(6), Grid(128), 4, None
    for feet in (27, 18):
        yield "short", Fixture(vertical_m=34 * FOOT, radial_m=feet * FOOT), Grid(128), 4, None


def row(case, fixture, grid, count, reading):
    result = solve(fixture, grid, count)
    sky, down = result.propagating()
    r = result.current_r
    peak = abs(r).argmax()
    return {
        "case": case,
        "count": count,
        "height_mm": fixture.height * 1000,
        "clearance_mm": fixture.lift_m * 1000,
        "vertical_ft": fixture.vertical_m / FOOT,
        "radial_ft": fixture.radial_m / FOOT,
        "jacket_mm": fixture.sleeve_m * 1000,
        "eps_real": fixture.jacket.real,
        "eps_imag": fixture.jacket.imag,
        "soil_eps": fixture.ground[0],
        "soil_S_m": fixture.ground[1],
        "hub_mm": fixture.hub_m * 1000,
        "drive_mm": fixture.drive_m * 1000,
        "panels": grid.panels,
        "gauss": grid.order,
        "angular": grid.angular,
        "transform": grid.transform,
        "fine": int(grid.fine),
        "isolated": int(grid.isolated),
        "copper": int(fixture.copper),
        "R_ohm": result.z.real,
        "X_ohm": result.z.imag,
        "read_R_ohm": "" if reading is None else reading.real,
        "read_X_ohm": "" if reading is None else reading.imag,
        "accepted_mW": 1000 * result.accepted,
        "sky_mW": 1000 * sky,
        "propagating_soil_mW": 1000 * down,
        "peak_m": result.radial.edges[peak],
        "peak_to_base": abs(r[peak] / r[0]),
        "residual": result.residual,
        "min_charge_m": result.min_charge,
        "min_work_ohm": result.min_work,
        "max_work_ohm": result.max_work,
    }


def write(stream, cases):
    writer = csv.writer(stream, lineterminator="\n")
    for index, args in enumerate(cases):
        result = row(*args)
        if index == 0:
            writer.writerow(result)
        writer.writerow([v if isinstance(v, str) else f"{v:.11g}" for v in result.values()])
        stream.flush()


def main():
    groups = {"predictions": predictions, "controls": controls, "numerical": numerical}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", choices=groups)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.smoke:
        write(sys.stdout, [next(predictions())])
        return
    if args.output is not None:
        args.output.mkdir(parents=True, exist_ok=True)
    for name, group in groups.items():
        if args.group and args.group != name:
            continue
        if args.output is None:
            write(sys.stdout, group())
        else:
            with (args.output / f"{name}.csv").open("w", newline="") as file:
                write(file, group())


if __name__ == "__main__":
    main()
