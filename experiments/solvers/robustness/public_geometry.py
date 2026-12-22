"""Screen resolved wire spans for duplicate metal and possible missed contacts."""

import argparse
import csv
from pathlib import Path
import sys
import warnings

import numpy as np

from antsolve import AccuracyWarning, DefaultSolver, Unsupported
from antsolve.design.physical import _distance
from antsolve.solvers import deck
from ..default.programs import programs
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


def preflight(cache, writer):
    """Compare resolved schedules and early refusals with the original full replay."""
    reference = Path(__file__).resolve().parents[1] / "default/evidence/programs.csv"
    with reference.open() as stream:
        previous = {(r["panel"], r["id"]): r for r in csv.DictReader(stream)}
    writer.writerow(["panel", "id", "actions", "status", "diagnostic"])
    solver = DefaultSolver()
    for case in programs(cache):
        panel, name = case[:2]
        before = previous.pop((panel, name))
        program = load(case)
        count = len(program.executions)
        with warnings.catch_warnings(record=True) as notes:
            warnings.simplefilter("always", AccuracyWarning)
            try:
                deck._preflight(solver, program, 1)
            except Unsupported as exc:
                status, reason = "Unsupported", exc.reason
            else:
                status, reason = "ok", ""
        messages = [str(w.message) for w in notes]
        if reason and reason not in messages:
            messages.append(reason)
        writer.writerow([panel, name, count, status, " | ".join(messages)])
        if count != int(before["actions"]) or status != before["status"]:
            raise ValueError(f"changed action count or preflight decision for {name}")
    if previous:
        raise ValueError(f"missing archived programs: {sorted(previous)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument(
        "--preflight",
        action="store_true",
        help="run the current Antsolve deck checks without assembling a matrix",
    )
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if args.preflight:
        return preflight(args.cache, writer)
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
