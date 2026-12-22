"""One convention for the two independent feeder calculations."""

import csv
from dataclasses import asdict, dataclass
from pathlib import Path

FREQUENCY = 7.1e6
COPPER = 58e6
A, B = 0.001, 0.0015
JACKET = 2.3 - 0.01j
WALL = 4 - 0.2j
GAP = 0.050
Z = tuple(2 + i / 2 for i in range(25))
GUIDES = (
    "guide_equal",
    "guide_offset",
    "fine_equal",
    "fine_offset",
    "short_equal",
    "mirror_offset",
    "edge_equal",
    "edge_offset",
)


@dataclass(frozen=True)
class Balance:
    impedance: complex
    accepted_W: float
    sky_W: float
    soil_W: float
    copper_W: float
    jacket_W: float
    wall_W: float
    residual: float

    @property
    def discrepancy(self):
        total = self.sky_W + self.soil_W + self.copper_W + self.jacket_W + self.wall_W
        return abs(total / self.accepted_W - 1)


def save(path, case, state, power, first, second):
    """One row per solve with upward leg currents, six powers and linear residual."""
    row = dict(case=case, state=state, **asdict(power))
    for i, (p, q) in enumerate(zip(first, second, strict=True)):
        row[f"plus_{i}_A"] = complex(p)
        row[f"minus_{i}_A"] = complex(q)
    if len(first) != len(Z):
        raise ValueError("expected all 25 heights")
    with Path(path).open("x", newline="") as dst:
        writer = csv.DictWriter(dst, list(row), lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)
    print(
        case,
        state,
        complex(power.impedance),
        f"C at 8 m {(first[12] + second[12]) * 5e5} µA",
        f"power error {power.discrepancy:.3g}",
        flush=True,
    )
