"""One more signed-work decision on the same antennas at 1.1 times frequency."""

import argparse
from bisect import bisect_left
import csv
from dataclasses import replace
import sys

import numpy as np

from antsolve.kernels import Plan

from .evaluate import far, solve
from .fixtures import HERE, NAMES, groups
from .signed import members
from .subdivision import refined
from .theory import account


def read(name):
    with (HERE / "evidence" / f"{name}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def original_order():
    frozen = read("signed-predictions")
    for name in NAMES:
        rows = [r for r in frozen if r["case"] == name]
        ranks = {int(r["group"]): int(r["rank32"]) for r in rows}
        ids = list(range(1, len(groups(name)) + 1))
        if len(rows) != len(ids) or sorted(ranks) != ids or sorted(ranks.values()) != ids:
            raise ValueError(f"invalid frozen ranking for {name}")
        yield name, sorted(ranks, key=ranks.get)


def model(name, selected):
    m = refined(name, selected=selected)
    return replace(m, f=1.1 * m.f)


def remaining(name, first):
    """Each preceding bisected original span adds one index on the new mesh."""
    split = members(name, first, False)
    for group in range(1, len(groups(name)) + 1):
        if group != first:
            yield group, [i + bisect_left(split, i) for i in members(name, group, False)]


def predictions():
    for name, order in original_order():
        first = order[0]
        plan = Plan(model(name, (first,)))
        g = plan.geometry()
        abc = plan.solve(g)[-1]
        _, low = far(plan, g, abc, 12)
        _, watts = far(plan, g, abc, 24)
        power, _, coarse = account(plan, g, abc, 16)
        _, _, high = account(plan, g, abc, 32)
        pin = power["accepted_W"]
        if (
            pin <= 0
            or not np.isfinite([pin, watts, low]).all()
            or not np.isfinite([coarse, high]).all()
        ):
            raise ValueError(name)
        rows = [
            dict(
                case=name,
                first=first,
                group=i,
                original_rank32=order.index(i) + 1,
                frequency_MHz=plan.m.f,
                accepted_W=pin,
                excess_W=watts - pin,
                defect_pp=100 * (watts / pin - 1),
                defect12_pp=100 * (low / pin - 1),
                V16_W=coarse[idx].sum().item(),
                V32_W=high[idx].sum().item(),
            )
            for i, idx in remaining(name, first)
        ]
        for k in (16, 32):

            def score(row):
                return np.sign(row["excess_W"]) * row[f"V{k}_W"]

            for rank, row in enumerate(sorted(rows, key=lambda r: (-score(r), r["group"])), 1):
                row[f"rank{k}"] = rank
                row[f"direction{k}"] = int(np.sign(score(row)))
        yield from rows


def trials():
    predicted = read("repeat-predictions")
    for name, order in original_order():
        rows = [r for r in predicted if r["case"] == name]
        keys = [(int(r["first"]), int(r["group"])) for r in rows]
        if keys != [(order[0], i) for i in sorted(order[1:])]:
            raise ValueError(f"wrong second choices for {name}")
        results = []
        for row, (first, group) in zip(rows, keys, strict=True):
            m = solve(model(name, (first, group)))
            defect = 100 * (m.watts / m.accepted - 1)
            before = abs(float(row["defect_pp"]))
            results.append(
                dict(
                    case=name,
                    first=first,
                    group=group,
                    segments=m.n,
                    accepted_W=m.accepted,
                    far_W=m.watts,
                    defect_pp=defect,
                    defect12_pp=100 * (m.low_order_watts / m.accepted - 1),
                    change_abs_pp=abs(defect) - before,
                    observed=int(np.sign(round(before, 6) - round(abs(defect), 6))),
                )
            )
        errors = [round(abs(r["defect_pp"]), 6) for r in results]
        for row, d in zip(results, errors, strict=True):
            yield dict(**row, rank=1 + sum(e < d for e in errors), tied_others=errors.count(d) - 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("predict", "evaluate"))
    args = parser.parse_args()
    data = predictions() if args.action == "predict" else trials()
    writer = None
    for row in data:
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
