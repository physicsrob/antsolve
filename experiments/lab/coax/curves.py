"""Stored TEM projection data and reference-plane translations (stdlib)."""

from cmath import exp
from math import pi, sqrt
from pathlib import Path

from ..delta.curves import Curve, MHZ, admittance, read

HERE = Path(__file__).resolve().parent
SHIFTS_MM = (-12.7, -6.35, -1, 1, 6.35, 12.7)


def translate(y, x, z0, depth_mm):
    """Uncorrected reading at a coaxial plane below the infinite flange."""
    gamma = (1 - 0.002 * z0 * y) / (1 + 0.002 * z0 * y)
    beta = 2 * pi * x * sqrt(2.3) / 203.2
    gamma *= exp(-2j * beta * depth_mm)
    return 500 * (1 - gamma) / (z0 * (1 + gamma))


def tracks(folder=HERE):
    data = {}
    for part in ("screen", "curves"):
        for row in read(folder / (part + ".csv")):
            name, x = row["case"], float(row["x"])
            if x in data.setdefault(name, {}):
                raise ValueError("duplicate point")
            y = admittance(row)
            data[name][x] = y
            if name == "continuation":
                z0 = float(row["z0"])
                for shift in SHIFTS_MM:
                    data.setdefault(f"plane{shift:+g}", {})[x] = translate(y, x, z0, shift)
    return {name: Curve(points) for name, points in data.items()}


if __name__ == "__main__":
    for name, c in tracks().items():
        x = c.crossing()
        print(f"{name:14} x={x:.7f} MHz={x * MHZ:.4f} G={c(x).real:.4f} B46={c(0.46).imag:.4f}")
