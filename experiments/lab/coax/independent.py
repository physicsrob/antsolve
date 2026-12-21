"""Independent Green-function checks for the vacuum and coated monopoles."""

import csv
from pathlib import Path
import sys

from .boundary import solve


def cases():
    for f in (2.133, 2.19):
        yield "vacuum", 0.00117, 0.00220, 0.03125, 1.0, f * 1e3 * 0.0625 / 299.8, None
    for name, eps in (("bare", None), ("transparent", 1.0)):
        yield name, 0.000315, 0.00185, 0.1016, 2.3, 0.43, eps
    for x in (0.4, 0.43, 0.46):
        yield "continuation", 0.000315, 0.00185, 0.1016, 2.3, x, 2.3


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    with (folder / "independent.csv").open("x", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("case", "x", "n", "G_mS", "B_mS"))
        for name, a, b, h, fill, x, eps in cases():
            for n in (12, 24):
                y = 1000 * solve(a, b, h, fill, x, n, upper=eps)
                writer.writerow((name, x, n, y.real, y.imag))
                handle.flush()
                print(name, x, n, y, flush=True)
