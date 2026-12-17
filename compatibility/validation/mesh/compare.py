"""Join frozen original rankings to held-back observations by case and group IDs."""

import argparse
import csv
from math import isfinite
from pathlib import Path
from statistics import median
import sys

from .evaluate import interventions
from .fixtures import HERE, NAMES, groups

DISTANCES = ("dZ3_ohm", "dE3_relative", "dZ4_ohm", "dE4_relative")


def rows(path):
    with path.open(newline="") as f:
        data = list(csv.DictReader(f))
    if {r["case"] for r in data} != set(NAMES):
        raise ValueError(f"unexpected set of cases in {path}")
    return data


def nominations(name, predictions, rank):
    by_rank = sorted((r for r in predictions if r["case"] == name), key=lambda r: int(r[rank]))
    order = tuple(int(r["group"]) for r in by_rank)
    expected = list(range(1, len(groups(name)) + 1))
    if sorted(order) != expected or [int(r[rank]) for r in by_rank] != expected:
        raise ValueError(f"incomplete or duplicate nominations for {name}")
    return order


def index(name, outcomes):
    """Validate the trial set before reporting any ranks."""
    expected = {(key, ()) for key in ("original", "all-2", "all-3", "all-4")}
    expected.update(("split", ids) for ids in interventions(name))
    results = {}
    for r in outcomes:
        if r["case"] != name:
            continue
        ids = tuple(int(r[k]) for k in ("g1", "g2") if r[k])
        key = (r["treatment"], ids)
        if key not in expected or key in results:
            raise ValueError(f"unexpected or duplicate {name} trial {key}")
        values = {k: float(r[k]) for k in ("defect_pp", *DISTANCES)}
        if not all(map(isfinite, values.values())):
            raise ValueError(f"nonfinite result for {name} trial {key}")
        results[key] = values
    if set(results) != expected:
        raise ValueError(f"incomplete trial set for {name}")
    return results


def comparisons(predictions, outcomes):
    for name in NAMES:
        results = index(name, outcomes)
        baseline = results["original", ()]
        base = baseline["defect_pp"]
        for budget in (1, 2):
            changes = {
                ids: abs(row["defect_pp"])
                for (kind, ids), row in results.items()
                if kind == "split" and len(ids) == budget
            }
            # Rank absolute errors in percentage points, tied at the sixth decimal.
            errors = [round(v, 6) for v in changes.values()]
            best = min(changes, key=changes.get)
            for predictor, rank in (("tangent", "rank"), ("flux", "flux_rank")):
                top = nominations(name, predictions, rank)[:budget]
                ids = tuple(sorted(top))
                proposal = results["split", ids]
                error = round(changes[ids], 6)
                better = sum(e < error for e in errors)
                yield dict(
                    case=name,
                    budget=budget,
                    predictor=predictor,
                    groups="+".join(map(str, top)),
                    choices=len(errors),
                    original_pp=base,
                    proposed_pp=proposal["defect_pp"],
                    change_abs_pp=changes[ids] - abs(base),
                    median_abs_pp=median(changes.values()),
                    best_groups="+".join(map(str, best)),
                    best_abs_pp=changes[best],
                    better=better,
                    rank=better + 1,
                    tied_others=errors.count(error) - 1,
                    **{f"change_{k}": proposal[k] - baseline[k] for k in DISTANCES},
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--evidence", type=Path, default=HERE / "evidence")
    path = parser.parse_args().evidence
    data = list(comparisons(rows(path / "predictions.csv"), rows(path / "outcomes.csv")))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(data[0]), lineterminator="\n")
    writer.writeheader()
    for row in data:
        writer.writerow({k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
