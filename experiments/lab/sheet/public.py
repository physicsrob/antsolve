"""Independent of solve.py. Run the public backend at each IE abscissa."""

import argparse
import csv
from pathlib import Path

from ..delta.study import evaluate

HERE = Path(__file__).parent


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--markers", action="store_true", help="additional exact Jiao points")
    markers = cli.parse_args().markers
    source = "markers.csv" if markers else "coarse.csv"
    target = "public_markers.csv" if markers else "public.csv"
    cases = ("sheet",) if markers else ("sheet", "bare")
    with (HERE / source).open() as f:
        ratios = [float(row["x"]) for row in csv.DictReader(f)]
    results = [evaluate(name, x, 2, True) for name in cases for x in ratios]
    with (HERE / target).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)


if __name__ == "__main__":
    main()
