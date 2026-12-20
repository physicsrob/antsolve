"""Independent conductor responses for the arm swap and the supplied support position."""

import argparse
from dataclasses import asdict, replace
from pathlib import Path
from time import process_time

import numpy as np

from . import reactions
from .cylinders import FINE
from .mast import Mast
from .system import Doublet, Feed
from .tables import columns, number, save

ROD = Mast(64, 3)
QUADRATURE = reactions.Rule()
COARSE = reactions.Rule(axial=8, around=8, radial=7, decay=18, ratio=4.0)


def doublets(exchange, level=2):
    full = Doublet(exchange=exchange, level=level)
    yield "fine", full
    yield "wire_axial", replace(full, level=level - 1)
    yield "wire_quadrature", replace(full, order=8)


def bare(directory):
    for exchange in (0, 1, -1):
        for grid, wire in doublets(exchange):
            matrix = wire.matrix(directory)

            configs = [(grid, 2)]
            if grid == "fine":
                configs.append(("wire_angular", 1))
            for name, order in configs:
                yield dict(
                    grid=name,
                    **asdict(replace(wire, angular=order)),
                    **Feed(wire, matrix, order).bare(high=grid != "wire_quadrature"),
                )
            del matrix


def checks(wire, feed, rod, block, cross, gap, name, *, high=True):
    a = feed.bare(high=high)
    b = feed.loaded(rod, block, cross, gap, high=high)
    return dict(
        grid=name,
        gap_m=gap,
        **asdict(replace(wire, angular=feed.m)),
        support_axial=rod.axial,
        support_angular=rod.angular,
        **b,
        **columns(Fp0=number(a, "Fp"), Fq0=number(a, "Fq")),
    )


def support(directory, gap, *, level=3, full=ROD):
    if not 0.05 <= gap <= 2:
        raise ValueError("the supplied clearance must be in [0.05, 2] m")
    block = full.matrix(FINE)
    for grid, wire in doublets(0, level):
        matrix = wire.matrix(directory)
        feed = Feed(wire, matrix)
        cross = wire.interaction(full, gap, QUADRATURE, directory)
        yield checks(wire, feed, full, block, cross, gap, grid, high=grid != "wire_quadrature")
        if grid == "fine":
            small = Feed(wire, matrix, 1)
            yield checks(wire, small, full, block, cross[:, :, small.cols], gap, "wire_angular")
            del small
            for tag, rod in (
                ("support_axial", replace(full, axial=40)),
                ("support_angular", replace(full, angular=full.angular - 1)),
            ):
                ix = full.select(rod)
                yield checks(wire, feed, rod, block[np.ix_(ix, ix)], cross[:, ix, :], gap, tag)
            yield checks(wire, feed, full, full.matrix(), cross, gap, "support_quadrature")
            other = wire.interaction(full, gap, COARSE, directory)
            yield checks(wire, feed, full, block, other, gap, "mutual")
            del other
            for label, side in (("nearer", 0.95 * gap), ("farther", 1.05 * gap)):
                side = round(side, 15)
                if 0.05 <= side <= 2:
                    other = wire.interaction(full, side, QUADRATURE, directory)
                    yield checks(wire, feed, full, block, other, side, label)
                    del other
        del feed, cross, matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--gap", type=float, help="check the supplied clearance in metres")
    parser.add_argument("--first", action="store_true", help="repeat the first support meshes")
    args = parser.parse_args()
    if args.gap is None:
        if args.first:
            parser.error("--first requires --gap")
        rows = bare(args.cache)
        out = "doublet.csv"
    else:
        if args.first:
            rows = support(args.cache, args.gap, level=2, full=replace(ROD, angular=2))
            out = "support-first.csv"
        else:
            rows = support(args.cache, args.gap)
            out = "support.csv"
    data = []
    start = process_time()
    for row in rows:
        data.append(row)
        save(args.directory / out, data)
        print(row["exchange"], row["grid"], round(process_time() - start, 2), "CPU s", flush=True)


if __name__ == "__main__":
    main()
