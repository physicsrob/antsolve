"""Does a finite sheet account for the resistance change in Mann Table 2.3?

All calculations are at the measured frequency, with no frequency retuning.
The image impedance is twice the physical one. The square sheet is approximated
by circular disks with radii fixed by geometry. This is the research FEM model.
"""

from argparse import ArgumentParser
import csv
import math
from pathlib import Path
import sys

from experiments.lab.coax.fixture import Fixture
from experiments.lab.screen.curve import value
from experiments.lab.screen.disk import Disk

HERE = Path(__file__).resolve().parent
SIDE = 1.22
EQUAL_AREA = SIDE / math.sqrt(math.pi)
ROD = 0.003175
# Name, radius, dielectric inside idealized 50 ohm aperture, level, change in rod length.
TRIALS = (
    ("area", EQUAL_AREA, 1.0, 1, 0),
    ("infinite", EQUAL_AREA, 1.0, 1, 0),
    ("refined", EQUAL_AREA, 1.0, 2, 0),
    ("inscribed", SIDE / 2, 1.0, 1, 0),
    ("circumscribed", SIDE / math.sqrt(2), 1.0, 1, 0),
    ("ptfe_feed", EQUAL_AREA, 2.1, 1, 0),
    ("short", EQUAL_AREA, 1.0, 1, -1),
    ("long", EQUAL_AREA, 1.0, 1, 1),
)


def predict(height_mm, mhz, *, smoke=False):
    for name, radius, fill, level, change in TRIALS:
        if smoke and name not in ("area", "infinite"):
            continue
        height = (height_mm + change) / 1000
        wall = ROD * math.exp(50 * math.sqrt(fill) / 60)
        geo = Fixture(
            height=height, rod=ROD, pin=ROD, wall=wall, jacket=wall, eps=1.0, fill=fill
        )
        mesh = Disk(radius, level, geometry=geo)
        row = mesh.solve(
            2 * height * mhz * 1e6 / 299792458, infinite=name == "infinite"
        )
        z = 1000 / value(row)
        yield [height_mm, mhz, name, z.real, z.imag, row["residual"], row["balance"]]


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--smoke", action="store_true")
    args = cli.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "height_mm MHz case image_R_ohm image_X_ohm residual balance".split()
    )
    with (HERE / "table.csv").open() as f:
        for row in csv.DictReader(f):
            h = int(row["height_mm"])
            if args.smoke and h != 803:
                continue
            writer.writerows(predict(h, float(row["MHz"]), smoke=args.smoke))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
