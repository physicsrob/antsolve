"""Calculate equivalent dipole impedances at Mann's measured frequencies."""

from argparse import ArgumentParser
import csv
from dataclasses import astuple, replace
from pathlib import Path
import sys

from .model import grid, predict

HERE = Path(__file__).resolve().parent
CONTROLS = (74, 295, 803)
MAIN = ("square", "coarse", "coarse_disk")
ARCHIVE = MAIN + ("cap", "cap_disk", "coarse_rule")
OPTIONAL = ("disk", "fine", "quadrature", "rings")


def row(height, mhz, case):
    level = 0 if case.startswith(("coarse", "cap")) else (2 if case == "fine" else 1)
    cfg = grid(height / 1000, mhz, level)
    if case == "rings":
        cfg = replace(cfg, rings=2 * cfg.rings)
    options = {}
    if case in ("quadrature", "coarse_rule"):
        options.update(order=16, source_order=6, polar=24, azimuth=96)
    data = predict(
        height, mhz, cfg, disk=case.endswith("disk"), cap=case.startswith("cap"), **options
    )
    z, half, double = data["impedance"]
    return [
        height,
        mhz,
        case,
        *astuple(cfg),
        data["unknowns"],
        data["span_mm"],
        z.real,
        z.imag,
        half.real,
        half.imag,
        double.real,
        double.imag,
        data["below"][0],
        data["residual"],
        data["reciprocity"],
        data["balance"],
    ]


def main():
    with (HERE.parent / "york/table.csv").open() as f:
        table = {int(r["height_mm"]): float(r["MHz"]) for r in csv.DictReader(f)}
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--case", nargs="+", choices=ARCHIVE + OPTIONAL, default=ARCHIVE)
    cli.add_argument("--height", nargs="+", type=int, choices=table)
    args = cli.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        "height_mm MHz case divisions around rings axial foot unknowns span_mm "
        "image_R_ohm image_X_ohm half_R_ohm half_X_ohm double_R_ohm double_X_ohm "
        "below residual reciprocity balance".split()
    )
    for case in args.case:
        default = table if case in MAIN else (295,) if case == "coarse_rule" else CONTROLS
        for h in args.height or default:
            writer.writerow(row(h, table[h], case))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
