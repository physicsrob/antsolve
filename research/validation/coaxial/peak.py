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
        d = float(r["diameter_deg"])
        x, y = float(r["x_peak_px"]), float(r["y_peak_px"])
        low, high = float(r["y_lower_px"]), float(r["y_upper_px"])
        rlo, rhi = float(r["R_lower_ohm"]), float(r["R_upper_ohm"])
        if d in lab:
            raise ValueError(f"duplicate resistance station at {d}")
        if not (0 < x < 1276 and 0 < high < y < low < 1550 and rhi - rlo == 100):
            raise ValueError("peak outside the reading window")
        lab[d] = 10 * round((rlo + (low - y) / (low - high) * (rhi - rlo)) / 10)
    if tuple(lab) != (0.5, 1, 5):
        raise ValueError("unexpected resistance stations")
    return lab


def offsets(data, heights):
    shifts = {}
    for r in data:
        model, d = r["model"], float(r["diameter"])
        h = float(r["height"])
        key = model, d, h - heights[d]
        if key in shifts:
            raise ValueError(f"duplicate offset {key}")
        if model in ("gap", "disk", "plane") and not 0 <= float(r["residual"]) < 1e-4:
            raise ValueError(f"unresolved impedance at {key}")
        if model in SCREENS and not abs(float(r["power_defect"])) < 1e-3:
            raise ValueError(f"power check at {key}")
        shifts[key] = upper_zero(complex(float(r["R"]), float(r["X"])))
    return shifts


def readings():
    lab = peaks()
    heights = {d: h for d, h, z in observations() if z is None and d in lab}
    result = {}

    def record(name, d, level, z):
        key = name, d, int(level)
        if key in result:
            raise ValueError(f"duplicate impedance for {key}")
        result[key] = upper_zero(z)

    for group in ("native", "default"):
        for r in rows(HERE.parent / "expanded" / f"pipes-{group}.csv"):
            d = float(r["diameter"])
            if r["role"] == "reading" and d in lab:
                if float(r["height"]) != heights[d]:
                    raise ValueError("expected the measured height")
                model = "gap" if group == "default" else r["solver"]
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
    shifts = offsets(rows(HERE / "peak-edges.csv"), heights)
    edge_keys = {(m, d, delta) for m, d, lev in expected if lev == 1 for delta in (-1, 1)}
    if set(shifts) != edge_keys:
        raise ValueError(f"changed set of height offsets {set(shifts) ^ edge_keys}")
    return lab, result, shifts


def report():
    lab, values, shifts = readings()
    print(f"Zc {ZC:.3f} ohm. High real impedance required at the measured zero, in ohms.")
    for d, peak in lab.items():
        print(f"Diameter {d} deg, Fig. 2 peak about {peak}, ceiling {peak + ALLOWANCE}")
        for (model, station, level), val in values.items():
            if station != d or level != 1:
                continue
            tested = (shifts[model, d, -1], val, shifts[model, d, 1])
            fine = values.get((model, d, 2))
            print(
                model,
                *(round(x, 2) for x in tested),
                "minimum excess",
                round(max(min(tested) - peak - ALLOWANCE, 0), 2),
                "finer nominal",
                "—" if fine is None else round(fine, 2),
            )


if __name__ == "__main__":
    report()
