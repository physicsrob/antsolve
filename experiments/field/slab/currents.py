"""Post-hoc ring currents at 8 m, on the fine soil-backed wall discretization only."""

import argparse
import csv
from pathlib import Path

from .check import HERE, number


def verify(path):
    with Path(path).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if [row["case"] for row in rows] != ["bare", "loaded"]:
        raise ValueError("expected one bare and one loaded observation")
    for row in rows:
        if float(row["z_m"]) != 8 or float(row["voltage_V"]) != 1:
            raise ValueError("check measurement height and drive")
        first, second = number(row, "Iplus"), number(row, "Iminus")
        common, differential = number(row, "C"), number(row, "D")
        if (
            not abs(common - (first + second) / 2) < 1e-15
            or not abs(differential - (first - second) / 2) < 1e-15
        ):
            raise ValueError("check corresponding leg currents and the sign convention")
        if row["case"] == "bare" and not abs(common) < 1e-10:
            raise ValueError("bare exchange symmetry does not cancel the common current")
    return rows


def measure(folder, cache):
    from ...assembly.wirecheck.system import ring
    from .coupling import Coupling
    from .grid import Grid
    from .soil import GroundWire, Reflections, SoilSystem
    from .study import columns, full
    from .check import load

    fine = load(folder / "soil.csv")["fine"]
    setting = full(int(fine["n"]), int(fine["n"]) - 2, int(fine["wire_level"]))["fine"]
    if any(float(fine[k]) != x for k, x in setting.row().items()):
        raise ValueError("wire or volume settings differ from the original fine calculation")
    ground = GroundWire.assemble(setting.wire)
    feed = ground.feed(setting.wire, setting.angular, cache)
    reflected = Reflections(ground)
    direct = Coupling.compute(setting.wire, setting.sampler, setting.rule)
    grid = Grid(setting.n, setting.order)
    system = SoilSystem(feed, direct, grid, reflected)
    state = system.solve()
    if (
        abs(feed.z0 - number(fine, "air_Z")) > 1e-8
        or abs(system.impedance(state) - feed.z0 - number(fine, "dZ")) > 1e-8
    ):
        raise ValueError("the original fine impedances were not recovered")

    rows = []
    for label, coeff in (("bare", feed.j0), ("loaded", state.current)):
        solved = feed.currents(coeff)
        pos, neg = ring(solved, 1, 8.0), ring(solved, -1, 8.0)
        rows.append(
            dict(
                case=label,
                z_m=8.0,
                voltage_V=1.0,
                **columns(Iplus=pos, Iminus=neg, C=(pos + neg) / 2, D=(pos - neg) / 2),
            )
        )
    path = folder / "soil-currents.csv"
    with path.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    verify(path)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE)
    cli.add_argument("--cache", type=Path)
    cli.add_argument("--measure", action="store_true")
    args = cli.parse_args()
    if args.measure:
        measure(args.folder, args.cache)
    else:
        for observation in verify(args.folder / "soil-currents.csv"):
            c = number(observation, "C")
            d = number(observation, "D")
            print(f"{observation['case']} C {1e6 * c:.7g} µA, D {1e6 * d:.7g} µA")
