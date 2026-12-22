"""Calculate York resonances directly from dimensions. Save each solve as it finishes."""

import argparse
import csv
from pathlib import Path

from ..monopole.grid import solve
from ..square.wire import ENGINES, geometry
from .native import large_grid
from .search import HEIGHTS, SOLVERS, Unresolved, crossing, design_mhz, sweep

COLUMNS = (
    "height_mm solver level MHz span_mm size image_R_ohm image_X_ohm "
    "power_defect power_ratio coarse_power_ratio residual reciprocity"
).split()


def surface_result(port, span, mhz):
    from antsolve.solvers.joint.types import K_PER_HZ
    from ..square.observe import solve as surface_solve

    data = surface_solve([port], mhz * 1e6 * K_PER_HZ)
    z = data["impedance"][0]
    return dict(
        span_mm=1000 * span,
        size=port.surface.n,
        image_R_ohm=z.real,
        image_X_ohm=z.imag,
        power_defect=data["balance"],
        residual=data["residual"],
        reciprocity=data["reciprocity"],
    )


def native_result(paths, solver, deck, span, segments, mhz):
    run = large_grid if segments == 3000 else solve
    z, power, sparse = run(paths, solver, deck, mhz)
    return dict(
        span_mm=span,
        size=segments,
        image_R_ohm=2 * z.real,
        image_X_ohm=2 * z.imag,
        power_defect=abs(power - 1),
        power_ratio=power,
        coarse_power_ratio=sparse,
    )


def antenna(height, solver, level, paths):
    mhz = design_mhz(height)
    if solver == "default":
        from ..square.model import geometry as sheet, grid
        from ..square.sector import eighth

        length = height / 1000
        port, span = sheet(length, grid(length, mhz, level - 1))
        sector = eighth(port)
        return lambda f: surface_result(sector, span, f)
    if solver in ENGINES:
        deck, _, _, span, segments = geometry(height, mhz, level)
        return lambda f: native_result(paths, solver, deck, span, segments, f)
    raise ValueError(solver)


def collect(path, columns, cases, setup):
    """Resume only from a prefix that still follows the prescribed search."""
    with path.open("a+", newline="") as stream:
        stream.seek(0)
        reader = csv.DictReader(stream)
        header = reader.fieldnames
        if header and header != columns:
            raise ValueError("wrong trace header")
        previous = iter(list(reader))
        writer = csv.DictWriter(stream, columns, lineterminator="\n")
        if not header:
            writer.writeheader()
        for case in cases:
            inputs, axis, initial, calculate = setup(*case)

            def reactance(x):
                row = next(previous, None)
                if row is None:
                    row = dict(inputs, **{axis: x}, **calculate(x))
                    writer.writerow(row)
                    stream.flush()
                elif any(str(val) != row[key] for key, val in inputs.items()) or x != float(
                    row[axis]
                ):
                    raise ValueError(f"existing trace diverged before {case} at {x}")
                if not float(row["image_R_ohm"]) > 0:
                    raise ValueError(f"nonpositive input resistance for {case} at {x}")
                return float(row["image_X_ohm"])

            try:
                result = crossing(reactance, initial)
            except Unresolved as exc:
                result = str(exc)
            print(*case, result, flush=True)
        if next(previous, None) is not None:
            raise ValueError("unexpected data after the final case")


def arguments(description=__doc__):
    cli = argparse.ArgumentParser(description=description)
    cli.add_argument("trace", type=Path, help="new file or matching partial trace to resume")
    cli.add_argument("--height", type=int, nargs="+", choices=HEIGHTS, default=HEIGHTS)
    cli.add_argument("--native", nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    cli.add_argument("--solver", choices=SOLVERS, nargs="+")
    cli.add_argument("--level", type=int, choices=(1, 2), nargs="+", default=(1, 2))
    args = cli.parse_args()
    if args.solver is None:
        args.solver = ENGINES if args.native else ("default",)
    if not args.native and set(args.solver).intersection(ENGINES):
        cli.error("wire grids require --native BUILD ONEC")
    return args


if __name__ == "__main__":
    args = arguments()

    def setup(height, solver, level):
        inputs = dict(height_mm=height, solver=solver, level=level)
        return (
            inputs,
            "MHz",
            sweep(height, level),
            antenna(height, solver, level, args.native),
        )

    cases = [(h, s, n) for h in args.height for s in args.solver for n in args.level]
    collect(args.trace, COLUMNS, cases, setup)
