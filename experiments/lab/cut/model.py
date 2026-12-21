"""Predictions at a physical coaxial aperture in a finite metal ground disk."""

import csv
from pathlib import Path
import sys

TIP = (0, 4, 12, 32, 72)
FREQUENCIES = (600, 635, 675, 700)
CONTROL = (0, 4, 72)


def reflection(y):
    """50 ohm reflection of the actual monopole. y in siemens."""
    return (1 - 50 * y) / (1 + 50 * y)


def solve(tip, level):
    from ..coax.fixture import Domain, Fixture
    from ..screen.disk import Disk

    a, b = 0.0003175, 0.0018542
    geo = Fixture(rod=a, pin=a, jacket=b, wall=b, exposed=tip * 0.001)
    disk = Disk(0.3, level, shield=0.0025, geometry=geo)
    for f in FREQUENCIES if level == 1 else (635,):
        x = f * 2 * geo.height / 299.8
        cases = (
            ("disk", "image", "coax") if level == 1 and f == 635 and tip in CONTROL else ("disk",)
        )
        for case in cases:
            if case == "coax":
                row = Domain(geo, level).solve(x)
                y = 2 * row["Y"]
                power = row["accepted"]
                rad = row["radiated"]
            else:
                row = disk.solve(x, infinite=case == "image")
                y = 0.002 * complex(row["G_mS"], row["B_mS"])
                power = row["accepted_mW"] * 0.001
                rad = (row["upper_mW"] + row["lower_mW"]) * 0.001
            gamma = reflection(y)
            print(f, tip, case, level, round(abs(gamma), 5), round(rad / power - 1, 7), flush=True)
            yield dict(
                MHz=f,
                tip_mm=tip,
                case=case,
                level=level,
                n=row["n"],
                residual=row["residual"],
                G_mS=y.real * 1000,
                B_mS=y.imag * 1000,
                s11_re=gamma.real,
                s11_im=gamma.imag,
                accepted=power,
                radiated=rad,
            )


def run(target):
    with target.open("x", newline="") as f:
        writer = None
        for level in (1, 2):
            for tip in TIP:
                for r in solve(tip, level):
                    if writer is None:
                        writer = csv.DictWriter(f, fieldnames=list(r), lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(r)
                    f.flush()


if __name__ == "__main__":
    run(Path(sys.argv[1]))
