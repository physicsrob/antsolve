"""Screen resolved wire spans for duplicate metal and possible missed contacts."""

import argparse
import csv
from pathlib import Path
import sys

import numpy as np

from necneo.design.physical import _distance
from ..modern.programs import programs
from .public_soil import load


def candidates(wires):
    if len(wires) < 2:
        return
    points = np.asarray([(w.a, w.b) for w in wires])
    radii = np.asarray([w.radius for w in wires])
    lo = points.min(axis=1) - radii[:, None]
    hi = points.max(axis=1) + radii[:, None]
    edges = [frozenset((w.a, w.b)) for w in wires]
    links = set(edges)
    for j in range(1, len(edges)):
        overlap = ((lo[:j] <= hi[j]) & (hi[:j] >= lo[j])).all(axis=1)
        for i in np.flatnonzero(overlap):
            shared = edges[i] & edges[j]
            if len(shared) == 2:
                yield "duplicate", i + 1, j + 1, 0.0, False
            elif not shared:
                d = _distance(*points[i], *points[j])
                r = radii[i] + radii[j]
                if d <= r:
                    # A short connecting span can put two arms inside
                    # this clearance without any missing connection.
                    bridged = any(frozenset((a, b)) in links for a in edges[i] for b in edges[j])
                    yield "axis" if d < 1e-11 else "clearance", i + 1, j + 1, d / r, bridged


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        [
            "panel",
            "id",
            "duplicates",
            "axis",
            "clearance",
            "bridged",
            "span_a",
            "span_b",
            "min_gap_over_radii",
        ]
    )
    for case in programs(args.cache):
        event = load(case).executions[0]
        rows = list(candidates(event.model.wires))
        if rows:
            counts = [sum(row[0] == k for row in rows) for k in ("duplicate", "axis", "clearance")]
            _, i, j, value, _ = min(rows, key=lambda row: row[3])
            writer.writerow([*case[:2], *counts, sum(row[4] for row in rows), i, j, f"{value:.9g}"])


if __name__ == "__main__":
    main()
