"""Small standard-library utilities shared by the sweep and replay."""

from math import prod

RADII = (609.6, 457.2, 762.0)  # mm
SHIELD = 2.5
GRID = tuple(i / 100 for i in range(36, 52))
PLOTS = (0.42975, 0.43707)
SCALE = 299.8 / 0.2032  # MHz per unit x


def value(row):
    return complex(float(row["G_mS"]), float(row["B_mS"]))


def interpolate(data, x):
    """Local cubic on impedance, avoiding the sharp peak in admittance."""
    if x in data:
        return data[x]
    knots = sorted(data, key=lambda y: (abs(y - x), y))[:4]
    if len(knots) != 4 or not min(knots) < x < max(knots):
        raise ValueError("outside the curve")
    return 1 / sum(prod((x - z) / (y - z) for z in knots if y != z) / data[y] for y in knots)


def crossing(data):
    lo, hi = next((x, y) for x, y in zip(GRID, GRID[1:]) if data[x].imag > 0 >= data[y].imag)
    for _ in range(45):
        mid = (lo + hi) / 2
        if interpolate(data, mid).imag > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2
