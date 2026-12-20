"""Report the largest block discrepancy from saved norms, standard library only."""

import csv
from pathlib import Path


def main():
    limits = {
        "tetrahedra_direct_refinement": (1e-6, 1e-5),
        "tetrahedra_order6_vs_direct": (1e-4, 3e-4),
        "cubes_order6_vs_9": (1e-4, 3e-4),
        "cubes_order8_vs_9": (1e-5, 3e-5),
        "cubes_reciprocity": (5e-12, 5e-12),
    }
    discrepancies = {}
    with Path(__file__).with_name("checks.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = (row["check"], row["quantity"], row["block"])
            if key in discrepancies:
                raise ValueError(f"duplicate {key}")
            discrepancies[key] = float(row["difference_norm"]) / float(row["reference_norm"])
    ok = True
    print(f"{'Worst relative discrepancy':32} matrix      dx      dy      dz")
    for check, (value_limit, slope_limit) in limits.items():
        values = []
        for quantity in ("matrix", "dx", "dy", "dz"):
            errors = [discrepancies[check, quantity, block] for block in ("EJ", "EM", "HJ", "HM")]
            limit = value_limit if quantity == "matrix" else slope_limit
            ok &= all(0 <= e <= limit for e in errors)
            values.append(max(errors))
        print(f"{check:32}", " ".join(f"{e:8.2g}" for e in values))
    if not ok:
        raise SystemExit("One or more checks exceed their numerical limits.")


if __name__ == "__main__":
    main()
