"""Vary one specified liquid or dimension at a time. No fitting to impedance."""

import csv
from pathlib import Path
import sys

from .tank import Dipole, solve


def main():
    with Path(__file__).with_name("measurements.csv").open() as src:
        rows = list(csv.DictReader(src))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("MHz liquid vary percent R_ohm X_ohm balance".split())
    for mhz in sorted({int(r["MHz"]) for r in rows}):
        for key in ("length", "permittivity", "conductivity"):
            step = 2 if key == "length" else 6
            for offset in (-step, step):

                def scale(what):
                    return 1 + offset / 100 if key == what else 1

                for r in rows:
                    if int(r["MHz"]) != mhz:
                        continue
                    length = float(r["length_mm"]) * scale("length")
                    p = Dipole(mhz, length, float(r["axis_to_liquid_mm"]), 1)
                    eps = float(r["permittivity"]) * scale("permittivity")
                    sigma = float(r["conductivity_S_m"]) * scale("conductivity")
                    _, z, balance = next(
                        solve(p, eps - 1j * 59.96 * (299.8 / mhz) * sigma)
                    )
                    writer.writerow(
                        [mhz, r["liquid"], key, offset, z.real, z.imag, balance]
                    )


if __name__ == "__main__":
    main()
