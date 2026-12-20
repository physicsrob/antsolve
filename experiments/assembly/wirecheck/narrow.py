"""Independent conductor predictions at the three fixed supplemental gaps."""

import argparse
from dataclasses import asdict, replace
from hashlib import sha256
from pathlib import Path
from time import process_time

import numpy as np

from experiments.bends import fields, geometry, surface
from experiments.physics.coupled import pair

from . import mast, parallel, reactions
from .cylinders import FINE
from .narrow_system import Support
from .system import Doublet, Feed, cached
from .tables import ETA, columns, number, read, save


CENTRE = 0.00444
GAPS = {"nearer": 0.004218, "fine": CENTRE, "farther": 0.004662}
ROD = mast.Mast(96, 16)
RULE = parallel.Rule()
WIRE = Doublet(level=3)
OTHER = {
    "wire_axial": (replace(WIRE, level=2), RULE),
    "mutual_angular": (WIRE, replace(RULE, angle=64, around=12, other_angle=40, other_around=8)),
    "mutual_axial": (WIRE, replace(RULE, order=8)),
    "mutual_far": (
        WIRE,
        replace(RULE, distant=reactions.Rule(axial=6, around=8, radial=18, decay=18)),
    ),
    "nearer": (WIRE, RULE),
    "farther": (WIRE, RULE),
}
PARTS = ("center", "spectral", *OTHER)


def interaction(wire, gap, rule, directory):
    def assemble():
        y = parallel.mutual(wire.tube, wire.angular, ROD, gap, rule)
        return np.ascontiguousarray(y)

    source = Path(parallel.__file__).with_name("line.cpp")
    params = (wire, ROD, gap, rule, ETA, sha256(source.read_bytes()).hexdigest())
    return cached(
        directory, "short", params, (geometry, fields, surface, mast, reactions, parallel), assemble
    )


def record(name, wire, feed, support, angular, correction, cross, gap=CENTRE, rule=RULE):
    high = name != "wire_quadrature"
    a = feed.bare(high=high)
    b = support.response(feed, angular, correction, cross, gap, high=high)
    return dict(
        grid=name,
        gap_m=gap,
        **asdict(replace(wire, angular=feed.m)),
        support_axial=support.rod.axial,
        support_angular=angular,
        **b,
        **columns(Fp0=number(a, "Fp"), Fq0=number(a, "Fq")),
        polar=rule.order,
        near_support=rule.angle,
        near_wire=rule.around,
        opposite_support=rule.other_angle,
        opposite_wire=rule.other_around,
        far_axial=rule.distant.axial,
        far_around=rule.distant.around,
        far_radial=rule.distant.radial,
        far_decay=rule.distant.decay,
        branch=32 if name == "support_quadrature" else 40,
    )


def center(directory):
    cross = interaction(WIRE, CENTRE, RULE, directory)
    feed = Feed(WIRE, WIRE.matrix(directory))
    support = Support(ROD, FINE)
    for m, correction in support.corrections(cross[0], [12, 16]):
        tag = "fine" if m == 16 else "support_angular"
        yield record(tag, WIRE, feed, support, m, correction, cross)
    small = Feed(WIRE, feed.a, 1)
    yield record("wire_angular", WIRE, small, support, 16, correction, cross)
    del small, feed
    wire = replace(WIRE, order=8)
    other = Feed(wire, wire.matrix(directory))
    yield record("wire_quadrature", wire, other, support, 16, correction, cross)


def spectral(directory):
    cross = interaction(WIRE, CENTRE, RULE, directory)
    feed = Feed(WIRE, WIRE.matrix(directory))
    for name, rule, n in (("support_axial", FINE, 64), ("support_quadrature", pair.Rule(), 96)):
        support = Support(ROD, rule, axial=n)
        _, correction = next(support.corrections(cross[0], [16]))
        yield record(name, WIRE, feed, support, 16, correction, cross)
        del correction, support


def single(directory, name):
    wire, rule = OTHER[name]
    gap = GAPS.get(name, CENTRE)
    cross = interaction(wire, gap, rule, directory)
    feed = Feed(wire, wire.matrix(directory))
    support = Support(ROD, FINE)
    _, correction = next(support.corrections(cross[0], [16]))
    yield record(name, wire, feed, support, 16, correction, cross, gap, rule)


def generate(directory, name):
    if name == "center":
        return center(directory)
    if name == "spectral":
        return spectral(directory)
    return single(directory, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--part", choices=(*PARTS, "join"))
    args = parser.parse_args()
    start = process_time()
    for name in PARTS if args.part is None else (() if args.part == "join" else (args.part,)):
        rows = []
        for row in generate(args.cache, name):
            rows.append(row)
            print(row["grid"], round(process_time() - start, 2), "CPU s", flush=True)
            save(args.directory / f"narrow-{name}.csv", rows)
    if args.part in (None, "join"):
        rows = [row for name in PARTS for row in read(args.directory / f"narrow-{name}.csv")]
        save(args.directory / "narrow.csv", rows)


if __name__ == "__main__":
    main()
