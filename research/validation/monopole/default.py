"""Fourteen monopoles. Generate predictions using only the public API and dimensions."""

import argparse
from pathlib import Path

from ..expanded.engines import Deck, impedance, vertical
from ..paired.native import emit, rows


def trials(row):
    f = float(row["table_MHz"])
    yield "nominal", f, 0.625, 1
    yield "finer", f, 0.625, 2
    yield "pin", f, float(row["radius_mm"]), 1
    yield "filename", float(row["filename_MHz"]), 0.625, 1
    yield "plane", f, 0.625, 1


def default(row):
    from antsolve import DefaultSolver
    from antsolve.solvers.axial import CoaxialFeed

    solver = DefaultSolver()
    for role, f, pin, level in trials(row):
        feed = CoaxialFeed(pin / 1000, (2.095 / 0.625) * pin / 1000, epsilon_r=2.1)
        state = solver.solve_monopole(
            height=float(row["length_mm"]) / 1000,
            radius=float(row["radius_mm"]) / 1000,
            screen_radius=None if role == "plane" else float(row["disk_mm"]) / 1000,
            feed=feed,
            frequency_hz=f * 1e6,
            level=level,
        )
        power = (state.radiated_power(order=48) + state.absorbed_power()) / state.accepted_power
        z = state.impedance.item()
        yield dict(
            OSF_id=row["OSF_id"],
            model=role,
            MHz=f,
            pin_mm=pin,
            level=level,
            R_ohm=z.real,
            X_ohm=z.imag,
            residual=state.relative_residual,
            power_defect=power.item() - 1,
        )


def controls(row, paths):
    f = float(row["table_MHz"])
    length = float(row["length_mm"]) / 1000
    radius = float(row["radius_mm"]) / 1000
    for n in (15, 11, 21):
        deck = Deck((vertical(1, n, 0, length, radius),), 1, 1, 1, plane=True)
        for name in ("nec2", "opennec"):
            z = impedance(paths, deck, name, f)
            yield dict(
                OSF_id=row["OSF_id"], solver=name, MHz=f, segments=n, R_ohm=z.real, X_ohm=z.imag
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    cli.add_argument("--index", nargs="+", type=int, help="one-based row indices")
    args = cli.parse_args()
    inputs = rows(Path(__file__).with_name("reserve.csv"))
    if args.index:
        if not all(1 <= i <= len(inputs) for i in args.index):
            cli.error("--index must refer to the 14 reserved geometries")
        inputs = [inputs[i - 1] for i in args.index]
    if args.native:
        emit(v for row in inputs for v in controls(row, args.native))
    else:
        emit(v for row in inputs for v in default(row))
