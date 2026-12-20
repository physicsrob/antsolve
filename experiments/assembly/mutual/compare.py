"""Replay the saved matrix and translation-slope error budgets with the standard library."""

import csv
from pathlib import Path


LIMITS = {
    "parallel_direct": ("E", 1e-6, 1e-5),
    "bend_direct": ("EH", 5e-5, 2e-4),
    "gap_refine": ("E", 1e-6, 1e-5),
    "gap_exchange": ("E", 1e-10, 1e-10),
    "support_refine": ("E", 1e-6, 1e-5),
    "support_exchange": ("E", 1e-10, 1e-10),
    "cube_refine": ("EH", 1e-4, 1e-3),
}


def main():
    errors = {}
    with Path(__file__).with_name("checks.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            key = row["check"], row["quantity"], row["block"]
            if key in errors:
                raise ValueError(f"Duplicate {key}")
            errors[key] = float(row["difference_norm"]) / float(row["reference_norm"])
    print(f"{'Check':24} {'Matrix':>10}{'dx':>10}{'dy':>10}{'dz':>10}")
    failed = []
    for label, (blocks, value_limit, slope_limit) in LIMITS.items():
        for block in blocks:
            values = []
            for quantity in ("matrix", "dx", "dy", "dz"):
                key = label, quantity, block
                value = errors.pop(key)
                if not 0 <= value <= (value_limit if quantity == "matrix" else slope_limit):
                    failed.append(key)
                values.append(value)
            print(f"{label + ' ' + block:24}", "".join(f"{x:10.3g}" for x in values))
    if errors or failed:
        raise SystemExit(f"Out of budget {failed}, unrecognized entries {list(errors)}")


if __name__ == "__main__":
    main()
