"""Could moving along the frequency axis match both components of admittance?"""

import argparse
import csv
from pathlib import Path
import sys

from .read import read

HERE = Path(__file__).resolve().parent
# Complete the coverage of the two markers' horizontal reading windows.
# Also check near the predicted low-side G crossing and B zero.
EXTRA = (0.9770, 0.9833, 0.9944, 1.0022)


def calculate():
    import torch
    from .model import admittance
    from .sweep import MESHES

    torch.set_num_threads(1)
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["perimeter_over_wavelength", "G_mS", "B_mS"])
    for x in EXTRA:
        y = admittance(x, "high", *MESHES["fine"])
        out.writerow([x, y.real, y.imag])
        sys.stdout.flush()


def report():
    data = read()["high"]
    ((xg, g),) = data["G"]
    ((xb, b),) = data["B"]
    print("Positions of G and B markers", xg, xb)
    print("If measured together, R (ohms)", (1000 / complex(g, b)).real)
    points = {}
    for name in ("samples", "solves", "components"):
        with (HERE / f"{name}.csv").open() as src:
            for row in csv.DictReader(src):
                if (
                    row.get("load", "high") != "high"
                    or row.get("mesh", "fine") != "fine"
                ):
                    continue
                x = float(row["perimeter_over_wavelength"])
                points[x] = complex(float(row["G_mS"]), float(row["B_mS"]))
    if not set(EXTRA).issubset(points):
        raise ValueError("missing direct calculations")
    print("L/lambda      G (mS)    B (mS)   R (ohms)   X (ohms)")
    for x, y in sorted(points.items()):
        z = 1000 / y
        print(f"{x:.7f}  {y.real:8.3f}  {y.imag:8.3f}  {z.real:9.3f}  {z.imag:9.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solve", action="store_true")
    args = parser.parse_args()
    if args.solve:
        calculate()
    else:
        report()
