"""Check stored measurements against the conductor heat and slope budgets."""

import csv
from math import isfinite
from pathlib import Path
import sys


def read(path):
    with path.open(newline="") as stream:
        for record in csv.DictReader(stream):
            row = {}
            for field, value in record.items():
                if field == "drive":
                    row[field] = value
                else:
                    row[field] = float(value)
                    if not isfinite(row[field]):
                        raise ValueError(f"{path}: nonfinite {field}")
            yield row


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def check(folder):
    wires = list(read(folder / "wire.csv"))
    pairs = list(read(folder / "pair.csv"))
    require(len(wires) == 4 and len(pairs) == 16, "incomplete loss study")
    frequencies = {r["hz"] for r in wires}
    require(len(frequencies) == 4, "missing isolated comparison")
    cases = {(r["hz"], r["x"], r["drive"]) for r in pairs}
    require(len(cases) == len(pairs), "duplicate pair result")
    for f in frequencies:
        for sign in ("equal", "opposite"):
            require((f, 1.1, sign) in cases, "missing 0.2 mm gap result")
    require(max(r["axial_max_error"] for r in wires) < 1e-12, "axial diffusion")
    require(max(abs(r["hoop_volume_error"]) for r in wires) < 1e-10, "circulation heat")
    for key in ("reference_change", "volume_error", "flux_error", "fd_0.0001", "fd_5e-05"):
        largest = max(abs(r[key]) for r in pairs)
        require(largest < 1e-6, key)
        print(f"{key:>18}    {largest:.3g}")
    valid = [r for r in pairs if r["x"] >= 1.1]
    require(len(valid) == 12, "incomplete resolved comparisons")
    for name, budget in (("heat", 0.01), ("slope", 0.03)):
        key = name + "_9"
        error = max(abs(r[key]) for r in valid)
        change = max(abs((r[name + "_8"] - r[key]) / (1 + r[key])) for r in valid)
        require(error <= budget, f"9 harmonics exceed the {name} budget")
        require(change <= budget / 2, f"8 to 9 harmonics move {name} too much")
        print(f"{name:>18}    error {error:.4%}    8 to 9 change {change:.4%}")
    print("Opposite currents in the unresolved 20 micrometre gap")
    tight = [r for r in pairs if r["x"] == 1.01 and r["drive"] == "opposite"]
    require(len(tight) == 2, "missing close-gap control")
    for row in tight:
        require(abs(row["slope_9"]) > 0.03, "reassess tight spacing limit")
        print(
            f"{row['hz'] / 1e6:14.4g} MHz    heat {row['heat_9']:.2%}    slope {row['slope_9']:.2%}"
        )


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent)
