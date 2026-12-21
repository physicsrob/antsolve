"""Optional comparison of ring-integrated upward leg currents at z = 8 m, in amperes."""

import argparse
from pathlib import Path

from ...field.slab.check import number
from .check import HERE, compare, load


def verify(row):
    if row["current_z_m"] != 8 or row["voltage_V"] != 1:
        raise ValueError("expected an 8 m cut at 1 V peak")
    for prefix in ("bare_", ""):
        pos = number(row, prefix + "Iplus")
        neg = number(row, prefix + "Iminus")
        c = number(row, prefix + "C")
        d = number(row, prefix + "D")
        if abs(c - (pos + neg) / 2) >= 1e-15 or abs(d - (pos - neg) / 2) >= 1e-15:
            raise ValueError("check the signs and normalization of both leg currents")
        if prefix and abs(c) >= 1e-10:
            raise ValueError("without the wall the common current should cancel")


def check(path, *, common=None, differential=None):
    rows = load(path, bare=False)
    for row in rows.values():
        verify(row)
    fine = rows["fine"]
    print(f"No wall |C| = {abs(number(fine, 'bare_C')):.4g} A")
    compare(rows, "C", common, floor=1e-7, step=1, limit=2)
    compare(rows, "D", differential, floor=1e-7, step=0.1, limit=0.1)
    print(f"With wall |C/D| = {100 * abs(number(fine, 'C') / number(fine, 'D')):.5f}%")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("path", nargs="?", type=Path, default=HERE / "volume.csv")
    cli.add_argument("--common", type=complex, help="surface common current in A with the wall")
    cli.add_argument(
        "--differential", type=complex, help="surface differential current in A with the wall"
    )
    check(**vars(cli.parse_args()))
