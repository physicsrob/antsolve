"""Sample the installed reflection operator on previously studied prescribed currents."""

import csv
from pathlib import Path

import torch

from antsolve.solvers.joint import _reflection, _spectrum
from tests.joint.test_reflection import K, SEA, SOIL, dense, panels


def evaluate(bodies, height, medium, order):
    x = torch.zeros((len(bodies), 3), dtype=torch.float64)
    x[:, 2] = height * 0.001 - 0.012
    v = torch.zeros_like(x)
    v[:, 2] = 1

    def matrix(shifts):
        z = _reflection.blocks(bodies, K, medium, tuple(shifts), order)
        return dense(z) if len(bodies) == 2 else z[0, 0]

    values = torch.func.jvp(matrix, (x,), (v,))
    counts = _spectrum.counts(bodies, K, medium, x.numpy(), order)
    return counts, values


def rows():
    for name, medium in (("air", 1 + 0j), ("pec", None), ("soil", SOIL), ("sea", SEA)):
        for height in (12, 3):
            if height == 3 and name == "air":
                continue
            bodies = panels() if height == 12 else panels()[:1]
            for order in (10, 14):
                counts, values = evaluate(bodies, height, medium, order)
                for quantity, z in zip(("reflected", "slope"), values, strict=True):
                    entries = [str(value).strip("()") for value in z.flatten().tolist()]
                    yield (
                        name,
                        height,
                        order,
                        *counts,
                        quantity,
                        *entries,
                        *([""] * (4 - len(entries))),
                    )


def main():
    results = list(rows())
    with Path(__file__).with_name("observed.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(
            (
                "case",
                "height_mm",
                "order",
                "propagating",
                "evanescent",
                "quantity",
                "11",
                "12",
                "21",
                "22",
            )
        )
        writer.writerows(results)


if __name__ == "__main__":
    main()
