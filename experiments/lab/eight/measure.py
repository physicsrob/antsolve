"""Evaluate the printed abscissas, then check interpolation and mesh error."""

from pathlib import Path
import csv
import sys

from ..delta.curves import read

HERE = Path(__file__).resolve().parent
PLOT = HERE.parent / "paper" / "peters_richmond.csv"
# The regular 0.36 ... 0.51 grid already exists in delta.
OUTER = (
    0.09,
    0.12,
    0.16,
    0.20,
    0.24,
    0.28,
    0.30,
    0.325,
    0.35,
    0.525,
    0.55,
    0.575,
    0.60,
    0.63,
    0.66,
    0.69,
    0.72,
    0.76,
)
FINE = (0.10153, 0.41672, 0.42909, 0.43954, 0.45633, 0.47604, 0.74740)


def plan():
    for r in read(PLOT):
        yield "symbol", float(r["length_over_lambda"]), 1
    for x in OUTER:
        yield "outer", x, 1
    for x in FINE:
        yield "check", x, 2


def calculate(target):
    from ..delta.study import evaluate

    with target.open("x", newline="") as handle:
        writer = None
        for role, x, level in plan():
            row = dict(role=role, **evaluate("inch", x, level, role != "outer"))
            if writer is None:
                writer = csv.DictWriter(handle, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            handle.flush()


if __name__ == "__main__":
    calculate(Path(sys.argv[1]))
