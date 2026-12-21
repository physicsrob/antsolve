"""Replay the frozen transverse controls with the Python standard library."""

from cmath import sqrt
from csv import DictReader
from math import acosh, isfinite, log, tau
from pathlib import Path
import sys

FREQUENCY = 1e7
SPEED = tau / (6.283185308 / 299800000)
ETA = 376.73
# Independently transcribed core radii and axis separations in mm.
LENGTHS = {
    "bare": (0.5, 0.8, 3.0),
    "equal": (0.5, 0.5, 2.2),
    "one": (0.6, 0.8, 2.8),
    "unequal": (0.5, 0.8, 2.4),
    "far": (0.5, 0.8, 5.0),
    "close": (0.5, 0.8, 2.32),
}


def _read(path):
    with path.open(newline="") as file:
        return list(DictReader(file))


def _value(row, name):
    if name in row:
        return float(row[name])
    return complex(float(row[name + "_re"]), float(row[name + "_im"]))


def _verify(value, target, label, tolerance=1e-10):
    if not abs(value - target) <= tolerance * abs(target):
        raise ValueError(f"{label} expected {target:.10g}, got {value:.10g}")


def _air(case):
    a, b, d = LENGTHS[case]
    return acosh((d**2 - a**2 - b**2) / (2 * a * b))


def _validate(row):
    case = row["case"]
    for name, value in row.items():
        if name not in ("case", "error") and not isfinite(float(value)):
            raise ValueError(f"nonfinite {name} on {case}")
    for key, limit in (
        ("residual", 2e-10),
        ("change", 1e-7),
        ("loss_error", 1e-8),
        ("material_error", 1e-8),
    ):
        if not 0 <= float(row[key]) <= limit:
            raise ValueError(f"{key} exceeds its limit on {case}")

    def near(key, expected):
        _verify(_value(row, key), expected, f"{case} {key}")

    c = _value(row, "C")
    h1, h2 = float(row["H1"]), float(row["H2"])
    if c.real <= 0 or c.imag > 0 or min(h1, h2) < 0:
        raise ValueError(f"passivity failure on {case}")
    angular = tau * FREQUENCY
    inductance = ETA * _air(case) / (tau * SPEED)
    near("Z0", sqrt(inductance / c))
    near("gamma", 1j * angular * sqrt(inductance * c))
    near("G", -angular * c.imag)
    _verify(h1 + h2, -2 * angular * c.imag, f"{case} heat")
    gamma, z0 = _value(row, "gamma"), _value(row, "Z0")
    _verify(h1 + h2, 4 * gamma.real * (1 / z0).real, f"{case} traveling wave decay")
    if case == "one":
        near("H2", 0)
    if case in ("bare", "equal"):
        near("G", 0)
    if case == "bare":
        a, b, d = LENGTHS[case]
        s = _air(case)
        t = (d**2 - a**2 - b**2) / (2 * a * b)
        near("C", tau / (SPEED * ETA * s))
        near("deps1", 0)
        near("dD", -1000 * c * d / (a * b * sqrt(t * t - 1) * s))


def check(folder):
    results = _read(folder / "results.csv")
    history = _read(folder / "refinement.csv")
    if [r["case"] for r in results] != list(LENGTHS):
        raise ValueError("unexpected comparison cases")
    expected = [(case, n) for case in LENGTHS for n in ((0,) if case == "bare" else (64, 128, 256))]
    if [(r["case"], int(r["order"])) for r in history] != expected:
        raise ValueError("missing or duplicate refinement")
    for row in history:
        rejected = row["case"] == "close" and row["order"] == "64"
        if rejected:
            if not row["error"].startswith("unresolved transverse harmonics"):
                raise ValueError("missing first unresolved order for the close case")
        elif row["error"]:
            raise ValueError("unexpected convergence failure")
        else:
            _validate(row)

    for first in results:
        rows = [r for r in history if r["case"] == first["case"] and not r["error"]]
        if any(v != rows[0][k] for k, v in first.items()):
            raise ValueError("the comparison must use the first successful order")
        for key in ("C", "G", "H1", "H2", "dD", "deps1", "Z0", "gamma"):
            for row in rows[1:]:
                _verify(_value(first, key), _value(row, key), key, 1e-7)

    # Quantify the omitted polarization if the two annuli merely add
    # their isolated radial voltage changes to the air solution.
    shift = log(2) * (1 / (2.3 - 0.04j) - 1) + log(1.3 / 0.8) * (1 / (4 - 0.16j) - 1)
    for row in results:
        case = row["case"]
        if case in ("unequal", "far"):
            p = _air(case)
            isolated = ETA / tau * sqrt(p * (p + shift))
            bias = abs(isolated / _value(row, "Z0") - 1)
            print(case, f"isolated radial approximation changes Z0 by {bias:.4%}")
    print("Largest required harmonic order", max(int(r["order"]) for r in results))
    for key in ("residual", "change", "material_error", "loss_error"):
        print(key, f"{max(float(r[key]) for r in results):.4g}")


if __name__ == "__main__":
    check(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
