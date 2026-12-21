"""Fixed predictions for fourteen disk experiments. No network or measured S11 input."""

import argparse
import csv
from pathlib import Path
import sys

from experiments.lab.coax.fixture import Fixture
from experiments.lab.screen.curve import value
from experiments.lab.screen.disk import Disk

HERE = Path(__file__).resolve().parent


def cases():
    with (HERE / "reserve.csv").open() as src:
        for row in csv.DictReader(src):
            yield row


def prediction(row, mesh, pin, f):
    wall = pin * (2.095 / 0.625)
    height = float(row["length_mm"]) / 1000
    fixture = Fixture(
        height=height,
        rod=float(row["radius_mm"]) / 1000,
        pin=pin,
        wall=wall,
        jacket=wall,
        eps=1.0,
        fill=2.1,
    )
    model = Disk(float(row["disk_mm"]) / 1000, mesh, geometry=fixture)
    solution = model.solve(2 * height * f * 1e6 / 299792458)
    z = 500 / value(solution)
    gamma = (z - 50) / (z + 50)
    return [
        row["OSF_id"],
        f,
        mesh,
        1000 * pin,
        z.real,
        z.imag,
        gamma.real,
        gamma.imag,
        abs(gamma),
        solution["residual"],
        solution["balance"],
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "OSF_id MHz level pin_mm R_ohm X_ohm real_S11 imag_S11 abs_S11 residual balance".split()
    )
    for row in cases():
        f = float(row["table_MHz"])
        for mesh, pin, mhz in (
            (1, 0.625, f),
            (2, 0.625, f),
            (1, float(row["radius_mm"]), f),
            (1, 0.625, float(row["filename_MHz"])),
        ):
            writer.writerow(prediction(row, mesh, pin / 1000, mhz))
            sys.stdout.flush()
            if args.smoke:
                return


if __name__ == "__main__":
    main()
