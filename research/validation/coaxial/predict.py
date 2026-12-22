"""Run Antsolve's coaxial aperture on published fixtures, in physical monopole ohms."""

from argparse import ArgumentParser
import csv
import math
from pathlib import Path
import sys

from antsolve import DefaultSolver
from antsolve.solvers.axial import CoaxialFeed, Jacket

from ..expanded.pipes import DEGREE, PIN, observations

VALIDATION = Path(__file__).resolve().parents[1]
LAB = VALIDATION.parents[1] / "experiments/lab"


def york():
    # Keep the analyzer frequency, under Antsolve's 299.8 Mm/s convention.
    rod = 0.003175
    feed = CoaxialFeed(rod, rod * math.exp(50 / 60))
    with (VALIDATION / "york/table.csv").open() as f:
        for row in csv.DictReader(f):
            height = int(row["height_mm"])
            for ground in (None, 1.22 / math.sqrt(math.pi)):
                yield (
                    "york",
                    height,
                    1,
                    dict(
                        height=height / 1000,
                        radius=rod,
                        screen_radius=ground,
                        frequency_hz=float(row["MHz"]) * 1e6,
                        feed=feed,
                    ),
                )


def hynes():
    # Only the four previously opened measurement files.
    for radius in (100, 187, 300, 450):
        for level in (1, 2):
            yield (
                "hynes",
                radius,
                level,
                dict(
                    height=0.125,
                    radius=0.0005,
                    screen_radius=radius / 1000,
                    frequency_hz=599.6e6,
                    feed=CoaxialFeed(0.000625, 0.002095, 2.1),
                ),
            )


def belgrade():
    # Keep the original in-band test. Evaluate each component directly
    # at its own marker centre, with no frequency interpolation.
    with (LAB / "belgrade/readings.csv").open() as f:
        for row in csv.DictReader(f):
            if (
                row["quality"] != "clear"
                or not 405 <= float(row["f_lo_MHz"]) <= float(row["f_hi_MHz"]) <= 625
            ):
                continue
            condition = row["condition"]
            frequency = float(row["f_MHz"])
            sleeve = Jacket(0.005, 2.1, start=0.0261) if condition == "coated" else None
            for level in (1, 2):
                yield (
                    f"{condition}_{row['component']}",
                    frequency,
                    level,
                    dict(
                        height=0.1262,
                        radius=0.003,
                        frequency_hz=frequency * 1e6,
                        feed=CoaxialFeed(0.003, 0.0069),
                        jacket=sleeve,
                    ),
                )


def brown():
    for diameter, height, measured in observations():
        case, station = ("curve_a", height) if measured is not None else ("figure_5", diameter)
        for screen in (None, 6 * 0.3048):
            for level in (1, 2) if height == 100 or diameter in (0.5, 9) else (1,):
                yield (
                    case,
                    station,
                    level,
                    dict(
                        height=height * DEGREE,
                        radius=diameter * DEGREE / 2,
                        frequency_hz=60e6,
                        screen_radius=screen,
                        feed=CoaxialFeed(PIN, 0.785 * 0.0254 / 2, pin_height=DEGREE),
                    ),
                )


CASES = {f.__name__: f for f in (york, hynes, belgrade, brown)}


def write(group):
    solver = DefaultSolver()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("case station screen_m level R_ohm X_ohm residual power_defect".split())
    for name, station, level, kw in CASES[group]():
        state = solver.solve_monopole(**kw, level=level)
        z = state.impedance.item()
        power = (state.radiated_power(order=48) + state.absorbed_power()) / state.accepted_power
        writer.writerow(
            [
                name,
                station,
                kw.get("screen_radius"),
                level,
                z.real,
                z.imag,
                state.relative_residual,
                power.item() - 1,
            ]
        )
        sys.stdout.flush()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("group", choices=CASES)
    write(cli.parse_args().group)
