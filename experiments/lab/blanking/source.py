"""Direct Maxwell probes with field extraction, shell and record controls."""

import csv
from math import tau
from pathlib import Path
import sys

from experiments.physics.jacket.maxwell import Axisymmetric, LENGTH
from .solid import Solid
from .sweep import SPAN, EPS

ANCHORS = [0.422578, 0.43222]
GRID = sorted([i / 200 for i in range(79, 98)] + ANCHORS)
VARIANTS = [
    ("linear", 1),
    ("linear", 2),
    ("linear", 4),
    ("outer", 1),
    ("outer", 2),
    ("outer", 4),
    ("inner", 2),
    ("inner", 4),
]


def rows():
    for span in (SPAN, LENGTH / 20):
        op = Axisymmetric.build(span, degree=3)
        for x in GRID:
            yield "open", span, 3, x, "jump", 1000 * op.solve(x, EPS)[0], None, None
        if span == SPAN:
            for t in (5, 10, 20):
                for x in ANCHORS:
                    y = op.solve(x - 1j / (tau * t), EPS)[0]
                    yield f"laplace{t}", span, 3, x, "jump", 1000 * y, None, None
        for p in (2, 3):
            fixed = Solid(span, p)
            for x in GRID if p == 3 else ANCHORS:
                for data in fixed.evaluate(x):
                    yield "solid", span, p, x, *data
    for mode, count in VARIANTS:
        for p in (2, 3):
            fixed = Solid(SPAN, p, mode, count)
            for x in GRID if p == 2 else ANCHORS:
                name, avg, _, _ = next(fixed.evaluate(x))
                yield f"{mode}{count}", SPAN, p, x, name, avg, None, None


def generate(path):
    path.mkdir(parents=True, exist_ok=True)
    with (path / "source.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            (
                "model",
                "span_mm",
                "degree",
                "x",
                "probe",
                "G_mS",
                "B_mS",
                "G0_mS",
                "B0_mS",
                "Gedge_mS",
                "Bedge_mS",
            )
        )
        prev = None
        for model, span, p, x, probe, *values in rows():
            if prev != (model, span, p):
                prev = (model, span, p)
                print(*prev, flush=True)
            data = [v for z in values for v in (("", "") if z is None else (z.real, z.imag))]
            writer.writerow((model, round(span * 1000, 6), p, x, probe, *data))
            file.flush()


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
