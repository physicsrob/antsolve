"""Frequency samples for synthetic finite-record tests of a coated dipole."""

import argparse
import csv
from pathlib import Path

from experiments.physics.jacket.maxwell import Axisymmetric

MODELS = {
    "pilot": (2, 128),
    "fine": (3, 96),
}
SPAN = 0.002
EPS = 2.3
UPPER = 1.375


def generate(path, label):
    degree, period = MODELS[label]
    filename = path / f"{label}.csv"
    path.mkdir(parents=True, exist_ok=True)
    if filename.exists():
        with filename.open(newline="") as f:
            stored = list(csv.DictReader(f))
        if any(float(r["x"]) != i / period for i, r in enumerate(stored)):
            raise ValueError("bad spectrum checkpoint")
    else:
        stored = []
    count = int(period * UPPER) + 1
    if len(stored) == count:
        print(label, "complete")
        return
    op = Axisymmetric.build(SPAN, degree=degree)
    print(label, op.mass.shape, len(stored), "to", count, flush=True)
    with filename.open("a" if stored else "w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        if not stored:
            writer.writerow(("x", "G_mS", "B_mS"))
        for i in range(len(stored), count):
            x = i / period
            y = 0j if not i else 1000 * op.solve(x, EPS)[0]
            writer.writerow((x, y.real, y.imag))
            f.flush()
            if i % 32 == 0:
                print(label, i, x, y, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--model", choices=MODELS)
    args = parser.parse_args()
    for name in [args.model] if args.model else MODELS:
        generate(args.directory, name)
