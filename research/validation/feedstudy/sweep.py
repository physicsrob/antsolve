"""Solve the two mountings at the published frequencies. Save each completed pair."""

import argparse
import csv
from pathlib import Path
from .launch import solve, Fixture

FREQUENCIES = (1140, 1280, 1060, 1120, 1160, 1180, 1200, 1340)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--mhz", type=int, nargs="+", choices=FREQUENCIES, default=FREQUENCIES)
    options = parser.parse_args()
    with options.path.open("x") as out:
        writer = None
        for mhz in options.mhz:
            for p in ("center", "corner"):
                row = dict(position=p, mhz=mhz, case="nominal", **solve(Fixture(position=p), mhz))
                print(row, flush=True)
                if writer is None:
                    writer = csv.DictWriter(out, tuple(row), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(
                    {k: f"{v:.12g}" if isinstance(v, float) else v for k, v in row.items()}
                )
                out.flush()


if __name__ == "__main__":
    main()
