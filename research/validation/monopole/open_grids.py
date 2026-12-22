"""The previously opened 125 mm cases, kept separate from the new predictions."""

import argparse
from pathlib import Path

from experiments.check_reports import input_rows

from .grid import HERE, fortran_cards, generate, grid, power
from ..paired.native import emit, rows
from ..paired.wires import pattern

RADII = (100, 187, 300, 450)
MEASURED = HERE.parents[2] / "experiments/lab/screen/measured.csv"


def metal(roots, radii=RADII, names=("nec2", "opennec")):
    inputs = [
        dict(OSF_id=str(r), table_MHz=599.6, disk_mm=r, radius_mm=0.5, length_mm=125) for r in radii
    ]
    for r in generate(roots, inputs, solvers=names):
        radius = r.pop("OSF_id")
        yield dict(disk_mm=radius, **r)


def from_listing(level, listing):
    ((tag, index, voltage, current, _, _),) = input_rows(listing)
    if (tag, index, voltage) != (1, 1, 1):
        raise ValueError("wrong drive")
    z = voltage / current
    gain = pattern(listing, ((1.5 * i, 2.25 * j) for i in range(121) for j in range(21)))
    return dict(
        level=level,
        R_ohm=z.real,
        X_ohm=z.imag,
        power_ratio=power(gain),
        coarse_power_ratio=power(gain, 2),
    )


def same_grid():
    import torch
    from antsolve import DefaultSolver

    torch.set_num_threads(1)
    with torch.no_grad():
        for level in (1, 2):
            deck = grid(0.100, 599.6, 0.0005, 0.125, level)[0]
            cards = deck.render("nec2", 599.6).replace("\nXQ\n", "\nRP 0 121 21 0 0 0 1.5 2.25\n")
            result = DefaultSolver(max_matrix_bytes=1536 * 1024**2).simulate(fortran_cards(cards))
            yield from_listing(level, result.listing)


def reference():
    measured = rows(MEASURED)
    wires = rows(HERE / "open-grid.csv")
    metal_disk = rows(HERE.parent / "coaxial/hynes.csv")
    if len(wires) != 16 or len(metal_disk) != 8 or len(measured) != 4:
        raise ValueError("expected two grids and two disk meshes for each open geometry")
    for row, radius in zip(measured, RADII, strict=True):
        if int(row["radius_mm"]) != radius:
            raise ValueError("unexpected measured disk")

        def get(name, level):
            if name == "default":
                (r,) = (
                    x
                    for x in metal_disk
                    if int(x["station"]) == radius and int(x["level"]) == level
                )
            else:
                (r,) = (
                    x
                    for x in wires
                    if int(x["disk_mm"]) == radius
                    and x["solver"] == name
                    and int(x["level"]) == level
                )
            return complex(float(r["R_ohm"]), float(r["X_ohm"]))

        values = [complex(float(row["deembed_R"]), float(row["deembed_X"]))]
        values += [get("nec2", 2), get("opennec", 2), get("default", 1)]
        yield radius, values


def matched():
    """Identical lossless wire decks on the two smallest-disk meshes."""
    metal_disk = rows(HERE / "matched.csv")
    wires = [r for r in rows(HERE / "open-grid.csv") if r["disk_mm"] == "100"]
    if len(wires) != 4 or len(metal_disk) != 2:
        raise ValueError("missing common wire-grid comparison")
    for level, n in (("1", 191), ("2", 319)):
        group = []
        for solver in ("nec2", "opennec", "default"):
            if solver == "default":
                (r,) = (x for x in metal_disk if x["level"] == level)
            else:
                (r,) = (x for x in wires if x["level"] == level and x["solver"] == solver)
                if int(r["segments"]) != n or float(r["MHz"]) != 599.6:
                    raise ValueError("mismatched screen")
            group.append((complex(float(r["R_ohm"]), float(r["X_ohm"])), float(r["power_ratio"])))
        yield n, group


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    group = cli.add_mutually_exclusive_group(required=True)
    group.add_argument("--native", nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    group.add_argument("--same-grid", action="store_true")
    args = cli.parse_args()
    emit(metal(args.native) if args.native else same_grid())
