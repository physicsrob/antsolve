"""Read original leg phasors in mA per volt. Coordinates are 200 dpi from the top left."""

import cmath
import csv
from dataclasses import dataclass
from math import radians, sin
from pathlib import Path

from .rods import HEIGHT, cuts

HERE = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Axis:
    """Pixel x limits, followed by (value, left y, right y) for marked ticks."""

    left: int
    right: int
    ticks: tuple

    def read(self, x, y):
        f = (x - self.left) / (self.right - self.left)
        if not 0 <= f <= 1:
            raise ValueError("point off chart")
        ticks = [(value, a + f * (b - a)) for value, a, b in self.ticks]
        for (v, lower), (w, upper) in zip(ticks, ticks[1:]):
            if upper <= y <= lower:
                return v + (w - v) * (lower - y) / (lower - upper)
        raise ValueError("point off chart")


AMPLITUDE = {
    "open250": Axis(
        218,
        627,
        (
            (0, 1154.5, 1154.5),
            (10, 1089.5, 1089.5),
            (20, 1026, 1026),
            (30, 962.5, 961),
            (40, 902.5, 903.5),
            (50, 836, 834),
        ),
    ),
    "open500": Axis(
        944,
        1372,
        (
            (0, 1026, 1024.5),
            (2, 959.5, 955.5),
            (3, 923.5, 920.5),
            (5, 855, 850.5),
            (6, 818, 815.5),
            (8, 749, 746),
        ),
    ),
    "folded250": Axis(
        954,
        1384,
        (
            (0, 1995, 1991.5),
            (2, 1926.5, 1921.5),
            (4, 1854.5, 1851.5),
            (6, 1784.5, 1782.5),
            (8, 1715, 1715),
        ),
    ),
}
PHASE = {
    "open250": Axis(
        215,
        625,
        (
            (-70, 798.5, 796),
            (-50, 767.5, 764.5),
            (0, 686, 682.5),
            (50, 605.5, 600.5),
            (100, 522, 518),
            (110, 503.5, 498.5),
        ),
    ),
    "open500": Axis(
        943,
        1371,
        (
            (-90, 697, 694),
            (-60, 670.5, 669),
            (0, 619.5, 616),
            (30, 593, 593),
            (150, 488, 485.5),
            (180, 460, 458.5),
        ),
    ),
    "folded250": Axis(
        952,
        1383,
        (
            (-70, 1694.5, 1694.5),
            (-50, 1659.5, 1658),
            (0, 1573, 1573),
            (50, 1486, 1485),
            (100, 1395.5, 1398),
        ),
    ),
}
# Digitized driven leg at the gap. The impedance comes from Table I or p. 1565.
GAP = {
    "open250": (625, 860.5, 21.8),
    "open500": (1372, 948, abs(122 - 454j)),
    "folded250": (1383, 1806.5, abs(188 + 36.4j)),
}


def phasor(row, leg):
    """Return one complex reading and a three-pixel ordinate sensitivity bound."""
    case = row["case"]
    x, y = (float(row[coord]) for coord in ("x_A", "y_A" + leg))
    u, v = (float(row[coord + leg]) for coord in ("x_phi", "y_phi"))
    mag = AMPLITUDE[case].read(x, y)
    angle = radians(PHASE[case].read(u, v))
    da = max(abs(AMPLITUDE[case].read(x, y + step) - mag) for step in (-3, 3))
    dp = max(abs(radians(PHASE[case].read(u, v + step)) - angle) for step in (-3, 3))
    return cmath.rect(mag, angle), da + 2 * mag * sin(dp / 2)


def observations():
    with (HERE / "readings.csv").open() as src:
        rows = csv.DictReader(src)
        for row, expected in zip(
            rows, ((c, p) for c in HEIGHT for p, _ in cuts(c)), strict=True
        ):
            key = row["case"], float(row["beta_z_rad"])
            if key != expected:
                raise ValueError("missing or out of order reading")
            (j1, b1), (j2, b2) = (phasor(row, i) for i in ("1", "2"))
            yield key, (j1, j2), (b1 + b2) / 2
