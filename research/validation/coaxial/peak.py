"""Does the high real impedance on the coax exceed the measured peak?"""

from math import isfinite, log, pi
from pathlib import Path

from ..expanded.pipes import observations
from ..paired.native import rows
from .height import SCREENS

HERE = Path(__file__).resolve().parent
ZC = 376.73 * log(0.785 / 0.25) / (2 * pi)
ALLOWANCE = 20


def upper_zero(z, zc=ZC):
    """Real impedance at positive real reflection, with no subtraction of near equals."""
    if not (z.real > 0 and isfinite(abs(z)) and 0 < zc < float("inf")):
        raise ValueError("expected finite passive input and a real positive line impedance")
    return (abs(z + zc) + abs(z - zc)) ** 2 / (4 * z.real)


def peaks():
    lab = {}
    for r in rows(HERE / "peak.csv"):
        d, x, y, low, high, rlo, rhi = map(float, r.values())
        if not (0 < x < 1276 and 0 < high < y < low < 1550 and rhi - rlo == 100):
            raise ValueError("peak outside the reading window")
        lab[d] = 10 * round((rlo + (low - y) / (low - high) * (rhi - rlo)) / 10)
    if tuple(lab) != (0.5, 1, 5):
        raise ValueError("unexpected resistance stations")
    return lab


def readings():
    lab = peaks()
    heights = {d: h for d, h, z in observations() if z is None and d in lab}
    result = {}

    def record(name, d, level, z):
        key = name, d, int(level)
        if key in result:
            raise ValueError(f"duplicate impedance for {key}")
        result[key] = upper_zero(z)

    for group in ("native", "modern"):
        for r in rows(HERE.parent / "expanded" / f"pipes-{group}.csv"):
            d = float(r["diameter"])
            if r["role"] == "reading" and d in lab:
                if float(r["height"]) != heights[d]:
                    raise ValueError("expected the measured height")
                model = "gap" if group == "modern" else r["solver"]
                record(model, d, r["level"], complex(float(r["R"]), float(r["X"])))
    for r in rows(HERE / "brown.csv"):
        d = float(r["station"])
        if r["case"] == "figure_5" and d in lab:
            surface = "disk" if r["screen_m"] else "plane"
            if surface == "disk" and float(r["screen_m"]) != SCREENS["disk"]:
                raise ValueError("unexpected screen radius")
            record(surface, d, r["level"], complex(float(r["R_ohm"]), float(r["X_ohm"])))
    expected = {
        (model, d, level)
        for d in lab
        for model in ("nec2", "opennec", "ek", "gap", "plane", "disk")
        for level in (1, 2)
        if level == 1 or d == 0.5 or model not in SCREENS
    }
    if set(result) != expected:
        raise ValueError(f"changed set of readings {set(result) ^ expected}")
    return lab, result


def report():
    lab, values = readings()
    print(f"Zc {ZC:.3f} ohm. High real impedance required at the measured zero, in ohms.")
    for d, peak in lab.items():
        print(f"Diameter {d} deg, Fig. 2 peak about {peak}, ceiling {peak + ALLOWANCE}")
        for (model, station, level), val in values.items():
            if station == d:
                print(
                    model, level, round(val, 2), "excess", round(max(val - peak - ALLOWANCE, 0), 2)
                )


if __name__ == "__main__":
    report()
