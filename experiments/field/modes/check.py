"""Verify current-transform comparisons with the standard library."""

from csv import DictReader
from math import isfinite
from pathlib import Path
import sys


def check(path):
    dimensions = {
        "fan": (11, 4),
        "closed": (11, 6),
        "bend": (11, 48),
        "flat": (12, 1),
        "tilted": (12, 1),
        "cylinder": (15, 20),
    }
    required = {(name, 10) for name in dimensions} | {("bend", 6), ("bend", 16)}
    errors = []
    with path.open(newline="") as f:
        for row in DictReader(f):
            name, order = row["geometry"], int(row["order"])
            if (name, order) not in required:
                raise ValueError("unexpected or duplicate transform comparison")
            required.remove((name, order))
            if (int(row["directions"]), int(row["unknowns"])) != dimensions[name]:
                raise ValueError("wrong number of modes or basis functions")
            if name == "cylinder":
                if row["ref_step"]:
                    raise ValueError("Bessel control uses no reference quadrature")
            elif not 0 <= float(row["ref_step"]) < 1e-7:
                raise ValueError(f"unresolved reference for {name}")
            peak = float(row["peak"])
            error = float(row["scaled_error"])
            limit = 1e-6 if order == 6 else 1e-8
            if not (
                isfinite(peak)
                and peak > 0
                and 0 <= error < limit
                and 0 <= float(row["abs_error"]) < peak * limit
            ):
                raise ValueError(f"failed {name} comparison at order {order}")
            if order == 10:
                errors.append(error)
    if required:
        raise ValueError(f"missing comparisons {required}")
    print(f"Maximum scaled transform difference at order 10 is {max(errors):.3g}")


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("controls.csv"))
