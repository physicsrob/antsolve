"""Signed inter-test work hypothesis on the same five antennas at 1.1 times frequency."""

import argparse
import csv
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from antsolve.kernels import Plan

from .evaluate import far
from .fixtures import HERE, NAMES, groups
from .subdivision import refined
from .theory import account


def members(name, group, split):
    """Zero-based children or original indices for one physical group."""
    chosen = set(groups(name)[group - 1])
    index = 0
    result = []
    for wire in refined(name, 1).wires:
        for i in range(1, wire.n + 1):
            if (wire.tag, i) in chosen:
                result.append(index)
                if split:
                    index += 1
                    result.append(index)
            index += 1
    return result


def observe(name, group=None):
    model = refined(name, selected=() if group is None else (group,))
    plan = Plan(replace(model, f=1.1 * model.f))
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
        raise ValueError((name, group))
    base = dict(
        case=name,
        frequency_MHz=plan.m.f,
        accepted_W=pin,
        excess_W=watts - pin,
        defect_pp=100 * (watts / pin - 1),
        defect12_pp=100 * (low / pin - 1),
    )
    ids = range(1, len(groups(name)) + 1) if group is None else (group,)
    for i in ids:
        idx = members(name, i, group is not None)
        yield dict(**base, group=i, V16_W=coarse[idx].sum().item(), V32_W=high[idx].sum().item())


def predictions():
    for name in NAMES:
        rows = list(observe(name))
        for order in (16, 32):

            def score(row):
                return np.sign(row["excess_W"]) * row[f"V{order}_W"]

            for rank, r in enumerate(sorted(rows, key=lambda x: (-score(x), x["group"])), 1):
                r[f"rank{order}"] = rank
                r[f"direction{order}"] = int(np.sign(score(r)))
        yield from rows


def trials(path):
    with path.open(newline="") as f:
        original = list(csv.DictReader(f))
    keys = [(name, i) for name in NAMES for i in range(1, len(groups(name)) + 1)]
    if [(r["case"], int(r["group"])) for r in original] != keys:
        raise ValueError("missing or duplicate original groups")
    for name in NAMES:
        results = []
        for base in original:
            if base["case"] != name:
                continue
            (r,) = observe(name, int(base["group"]))
            r["change_abs_pp"] = abs(r["defect_pp"]) - abs(float(base["defect_pp"]))
            r["observed"] = int(
                np.sign(round(abs(float(base["defect_pp"])), 6) - round(abs(r["defect_pp"]), 6))
            )
            r["change_W"] = r["excess_W"] - float(base["excess_W"])
            for k in (16, 32):
                delta = r[f"V{k}_W"] - float(base[f"V{k}_W"])
                r[f"change_group{k}_W"] = delta
                r[f"change_rest{k}_W"] = r["change_W"] - delta
            results.append(r)
        errors = [round(abs(row["defect_pp"]), 6) for row in results]
        for row, d in zip(results, errors, strict=True):
            yield dict(**row, rank=1 + sum(x < d for x in errors), tied_others=errors.count(d) - 1)
        print(f"Finished {name}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("predict", "evaluate"))
    parser.add_argument(
        "--predictions", type=Path, default=HERE / "evidence" / "signed-predictions.csv"
    )
    args = parser.parse_args()
    data = predictions() if args.action == "predict" else trials(args.predictions)
    writer = None
    for row in data:
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
