"""Compare against the separate open trace at actual analyzer frequencies.

Generate predictions without the analyzer file. Score using local originals only.
"""

import argparse
import csv
from pathlib import Path
from statistics import median
import sys

from .trace import crossing, read


HERE = Path(__file__).resolve().parent
# Closest in-band samples to 200, 300, ... 1400 MHz and a finer grid
# on the first dip. The measured minimum was known when choosing this grid.
GRID = tuple(
    min(1485, max(115, round(t * 1e6 / 875000))) for t in range(100, 1301, 100)
)
NEAR = tuple(range(480, 549, 4))
FREQUENCIES = tuple(100000000 + 875000 * i for i in sorted(set(GRID + NEAR)))


def target_level(f):
    return 2 if f <= 1e9 else 3


def predict(smoke):
    from experiments.lab.coax.fixture import Fixture
    from experiments.lab.screen.curve import value
    from experiments.lab.screen.disk import Disk

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("Hz level pin_mm R_ohm X_ohm residual balance".split())
    for adjustment, pin in ((-1, 1.0), (0, 1.0), (0, 1.25)):
        wall = pin / 1000 * 2.095 / 0.625
        geo = Fixture(
            height=0.13145,
            rod=0.001,
            pin=pin / 1000,
            wall=wall,
            jacket=wall,
            eps=1.0,
            fill=2.1,
        )
        for f in FREQUENCIES:
            if smoke and f not in (FREQUENCIES[0], 544500000, FREQUENCIES[-1]):
                continue
            x = 2 * geo.height * f / 299792458
            level = target_level(f) + adjustment
            # Disk sizes its absorbing region for x = 0.435. Keep the distance
            # to the absorber and its thickness in wavelengths at high f.
            mesh = Disk(0.45, level=level, geometry=geo, reach=min(1, 0.435 / x))
            row = mesh.solve(x)
            z = 500 / value(row)
            writer.writerow(
                [f, level, pin, z.real, z.imag, row["residual"], row["balance"]]
            )
            sys.stdout.flush()


def score(folder):
    with (HERE / "broadband.csv").open() as src:
        rows = list(csv.DictReader(src))
    raw = dict(read(folder, False))
    curves = {}
    for row in rows:
        grade = int(row["level"]) - target_level(int(row["Hz"]))
        curve = curves.setdefault((grade, float(row["pin_mm"])), {})
        z = complex(float(row["R_ohm"]), float(row["X_ohm"]))
        curve[int(row["Hz"])] = (z - 50) / (z + 50)
    if any(tuple(c) != FREQUENCIES for c in curves.values()):
        raise ValueError("incomplete prediction grid")
    for grade, pin in curves:
        worst = max(
            abs(float(x["balance"]))
            for x in rows
            if int(x["level"]) - target_level(int(x["Hz"])) == grade
            and float(x["pin_mm"]) == pin
        )
        print(grade, pin, "worst fractional power defect", worst)
    base = curves[0, 1.0]
    for key, curve in {**curves, "raw": raw}.items():
        points = [(f, curve[f]) for f in FREQUENCIES]
        f, g = min(points, key=lambda pair: abs(pair[1]))
        print(key, f"minimum |S11| = {abs(g):.5f} at {f / 1e6:.3f} MHz")
        for distance in (1.9, 0, -1.9) if key == "raw" else (0,):
            f0, r = crossing(points, distance / 1000)
            print(f"  {distance:+g} mm, first X zero {f0 / 1e6:.3f} MHz at {r:.3f} ohm")
        for indices in (GRID, NEAR):
            errors = {
                i: abs(
                    abs(curve[100000000 + i * 875000])
                    - abs(base[100000000 + i * 875000])
                )
                for i in indices
            }
            worst = max(errors, key=errors.get)
            print(
                f"  abs difference of |S11| from nominal over {len(indices)} samples,"
                f" median {median(errors.values()):.5f}, max {errors[worst]:.5f}"
                f" at {100 + 0.875 * worst:.3f} MHz"
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    if args.score:
        score(args.score)
    else:
        predict(args.smoke)
