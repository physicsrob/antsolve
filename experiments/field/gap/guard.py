"""Recheck the original thin sources with the installed work guard enabled."""

import csv
from dataclasses import replace

from .compare import HERE, pair, reference, transfer
from .study import RODS, WAVE, measure


def check():
    z, _, _ = reference()
    with (HERE / "conditioning-1.csv").open() as f:
        for row in csv.DictReader(f):
            b = float(row["radius_mm"])
            expected = transfer(z["air", 0.25], 0.25, b)
            try:
                case = replace(RODS, source_radius=b * 0.001)
                result = measure(case, WAVE, 1, 1.0, "air")
            except ArithmeticError as exc:
                if "gap voltage" not in str(exc):
                    raise
                print(f"{b:g} mm  {exc}")
                if abs(1 / pair(row, "Y_S") / expected - 1) < 0.001:
                    raise SystemExit("The guard rejected a previously resolved source") from exc
            else:
                relative = abs(1 / pair(result, "Y_S") / expected - 1)
                print(f"{b:g} mm  relative discrepancy {relative:.5g}")
                if not relative < 0.001:
                    raise SystemExit("Unresolved terminal work returned without a warning")


if __name__ == "__main__":
    check()
