"""Check the archived singular-integral comparison using the standard library."""

from csv import DictReader
from math import isfinite
from pathlib import Path
import sys


def check_controls(path):
    cases = {"arc": 17, "straight-turn": 17, "twisted": 17, "coaxial": 9}
    limits = {8: 2e-6, 12: 2e-9, 16: 2e-9}
    required = {(name, q) for name in cases for q in limits}
    errors = []
    with path.open(newline="") as f:
        for row in DictReader(f):
            name, q = row["geometry"], int(row["order"])
            if (name, q) not in required:
                raise ValueError("duplicate or unexpected control")
            required.remove((name, q))
            if int(row["unknowns"]) != cases[name]:
                raise ValueError("wrong current subspace")
            data = {key: float(value) for key, value in row.items() if key != "geometry"}
            if not all(map(isfinite, data.values())) or data["scale"] <= 0:
                raise ValueError("invalid matrix scale or nonfinite comparison")
            if not 0 <= data["ref_step"] < 1e-6:
                raise ValueError("independent integration needs further refinement")
            if not 0 <= data["error"] < limits[q] or not 0 <= data["reciprocity"] < 2e-13:
                raise ValueError(f"failed integral comparison for {name} at order {q}")
            if q == 12:
                errors.append(data["error"])
    if required:
        raise ValueError("missing controls")
    print(f"Order 12 maximum scaled error {max(errors):.3g}")


def check_radius(path):
    required = {1.5, 1.1, 1.05, 1.01, 1.005}
    with path.open(newline="") as f:
        for row in DictReader(f):
            ratio = float(row["radius_ratio"])
            if ratio not in required:
                raise ValueError("duplicate or unexpected bend radius")
            required.remove(ratio)
            for key in ("q8_to_q20", "q12_to_q20", "q16_to_q20", "rotate_q12"):
                if not 0 <= float(row[key]) < 2e-9:
                    raise ValueError(f"unresolved inner rim at {ratio} for {key}")
    if required:
        raise ValueError("missing bend radii")
    print("Five inside-rim refinement and frame rotation checks passed")


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent
    check_controls(folder / "controls.csv")
    check_radius(folder / "radius.csv")
