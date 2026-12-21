"""Compare all four real-earth reaction blocks against explicit perfect-plane images."""

import csv
from argparse import ArgumentParser
from math import isfinite
from pathlib import Path

PATH = Path(__file__).with_name("images.csv")


def record():
    import numpy as np

    from tests.joint.test_reflection import equivalent_images

    rows = []
    for i, j, quantity, test, ref in equivalent_images():
        for row in range(2):
            y, z = np.vsplit(test, 2)[row], np.vsplit(ref, 2)[row]
            count = 2 if j >= 2 else 1
            for col, (a, b) in enumerate(
                zip(np.hsplit(y, count), np.hsplit(z, count), strict=True)
            ):
                label = "EH"[row] + "JM"[col]
                rows.append((i, j, quantity, label, np.linalg.norm(b), np.linalg.norm(a - b)))
    with PATH.open("w", newline="") as f:
        data = csv.writer(f, lineterminator="\n")
        data.writerow(
            ("target", "source", "quantity", "block", "reference_norm", "difference_norm")
        )
        data.writerows(rows)


def replay():
    norms = {}
    with PATH.open(newline="") as f:
        reader = csv.reader(f)
        next(reader)
        for i, j, quantity, label, scale, difference in reader:
            key = int(i), int(j), quantity, label
            if (
                key in norms
                or not 0 < float(scale) < float("inf")
                or not isfinite(float(difference))
            ):
                raise ValueError(key)
            norms[key] = float(difference) / float(scale)
    print("Block      reaction      slope")
    for label in ("EJ", "EM", "HJ", "HM"):
        maxima = []
        for quantity in ("reaction", "slope"):
            values = [
                norms.pop((i, j, quantity, label))
                for i in (2, 3)
                for j in range(2 if label[1] == "M" else 0, i + 1)
            ]
            if not all(0 <= x <= 1e-5 for x in values):
                raise ValueError((label, quantity, values))
            maxima.append(max(values))
        print(f"{label:>3}   {maxima[0]:12.4g} {maxima[1]:10.4g}")
    if norms:
        raise ValueError(list(norms))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    if parser.parse_args().write:
        record()
    replay()
