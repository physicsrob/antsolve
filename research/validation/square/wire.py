"""Mann's square screen in NEC2DX and OpenNEC with an unchanged base interval."""

import argparse
from pathlib import Path

from ..expanded.engines import Deck, vertical
from ..expanded.rods import york
from ..monopole.grid import screen, solve
from ..paired.native import emit, rows

HERE = Path(__file__).resolve().parent
TABLE = HERE.parent / "york/table.csv"
RADIUS = 0.003175
HALF = 0.610
ENGINES = ("nec2", "opennec")


def geometry(height, mhz, level):
    length = height / 1000
    _, count = york(length)
    span = length / count
    wires, steps, depth, ratio = screen(HALF, mhz, RADIUS, level, square=True)
    if ratio != 1.0:
        raise ValueError("square grid must have full coverage")
    body = (count - 1) // 2
    metal = (vertical(1, 1, 0, span, RADIUS), vertical(3, body, span, length, RADIUS), *wires)
    return Deck(metal, 1, 1, 1), steps, depth, span * 1000, body + 1 + len(wires)


def generate(paths, engines=ENGINES, heights=None):
    for r in rows(TABLE):
        height, mhz = int(r["height_mm"]), float(r["MHz"])
        if heights and height not in heights:
            continue
        for level in (1, 2):
            deck, n, depth, span, count = geometry(height, mhz, level)
            for name in engines:
                z, ratio, sparse = solve(paths, name, deck, mhz)
                yield dict(
                    height_mm=height,
                    MHz=mhz,
                    solver=name,
                    level=level,
                    steps=n,
                    depth=depth,
                    span_mm=span,
                    segments=count,
                    image_R_ohm=2 * z.real,
                    image_X_ohm=2 * z.imag,
                    power_ratio=ratio,
                    coarse_power_ratio=sparse,
                )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", required=True, nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    cli.add_argument(
        "--height", nargs="+", type=int, choices=[int(r["height_mm"]) for r in rows(TABLE)]
    )
    cli.add_argument("--solver", nargs="+", choices=ENGINES, default=ENGINES)
    a = cli.parse_args()
    emit(generate(a.native, a.solver, a.height))
